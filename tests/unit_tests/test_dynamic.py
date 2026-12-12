"""Unit tests for dynamic (time-dependent) Monte Carlo."""
import subprocess

import h5py
import numpy as np
import pytest

import openmc
import openmc.lib

BETA, LAM, V, NUSF = 0.0065, 0.08, 2.0e4, 0.05


def _infinite_model(mode, ic=None):
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    lib = openmc.MGXSLibrary(groups, num_delayed_groups=1)
    xs = openmc.XSdata('fuel', groups, num_delayed_groups=1)
    xs.order = 0
    xs.set_total([0.2])
    xs.set_absorption([NUSF])
    xs.set_scatter_matrix(np.array([[[0.2 - NUSF]]]))
    xs.set_fission([NUSF / 2.5])
    xs.set_nu_fission([NUSF])
    xs.set_chi([1.0])
    xs.set_beta([BETA])
    xs.set_decay_rate([LAM])
    xs.set_inverse_velocity([1.0 / V])
    lib.add_xsdata(xs)
    lib.export_to_hdf5('mgxs.h5')

    mat = openmc.Material(material_id=1)
    mat.set_density('macro', 1.0)
    mat.add_macroscopic('fuel')
    mats = openmc.Materials([mat])
    mats.cross_sections = 'mgxs.h5'
    box = openmc.model.RectangularParallelepiped(
        -10, 10, -10, 10, -10, 10, boundary_type='reflective')
    geom = openmc.Geometry([openmc.Cell(cell_id=1, fill=mat, region=-box)])
    s = openmc.Settings()
    s.energy_mode = 'multi-group'
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box((-10, -10, -10), (10, 10, 10)))
    if mode == 'eigenvalue':
        s.particles = 2000
        s.batches = 30
        s.inactive = 10
        s.dynamic = {'particles': 20000, 'precursors': 20000}
    else:
        s.run_mode = 'fixed source'
        s.particles = 2000
        s.batches = 2
        s.dynamic = {'times': np.linspace(0, 0.02, 5), 'particles': 2000,
                     'precursors': 2000, 'initial_condition': ic,
                     'keff': 1.0}
    return openmc.Model(geom, mats, s)


def test_settings_roundtrip():
    s = openmc.Settings()
    s.dynamic = {'times': [0.0, 1e-3, 2e-3], 'particles': 100,
                 'precursors': 50, 'initial_condition': 'ic.h5',
                 'keff': 1.01, 'output': 'out.h5'}
    elem = s.to_xml_element()
    s2 = openmc.Settings.from_xml_element(elem)
    assert s2.dynamic['times'] == [0.0, 1e-3, 2e-3]
    assert s2.dynamic['particles'] == 100
    assert s2.dynamic['precursors'] == 50
    assert s2.dynamic['initial_condition'] == 'ic.h5'
    assert s2.dynamic['keff'] == pytest.approx(1.01)
    assert s2.dynamic['output'] == 'out.h5'

    with pytest.raises(ValueError):
        s.dynamic = {'times': [0.0, 0.0]}
    with pytest.raises(ValueError):
        s.dynamic = {'bogus': 1}


def test_initial_condition_and_stationarity(run_in_tmpdir):
    # Eigenvalue run writing the initial condition
    _infinite_model('eigenvalue').run()
    with h5py.File('initial_condition.h5', 'r') as f:
        n = f['neutrons']['wgt'].sum()
        prec = f['precursors'][()]
        assert f.attrs['filetype'].decode() == 'dynamic_initial_condition'
    # Equilibrium: C/n = beta/(lambda*Lambda), Lambda = 1/(v nu Sigma_f)
    exact = BETA / (LAM / (V * NUSF))
    assert prec['wgt'].sum() / n == pytest.approx(exact, rel=0.03)
    assert np.allclose(prec['decay_rate'], LAM)

    # Unperturbed transient through the step driver: stays stationary
    _infinite_model('fixed source', ic='initial_condition.h5'
                    ).export_to_model_xml()
    calls = []
    with openmc.lib.run_in_memory():
        res = openmc.lib.run_dynamic(
            before_step=lambda s, t0, t1: calls.append((s, t0, t1)),
            finalize=False)
    assert len(calls) == 2 * 4
    assert calls[0] == (0, 0.0, 0.005)
    assert res.data.shape == (2, 4, len(openmc.lib.DYNAMIC_COLUMNS))
    assert np.allclose(res.initial[:, 0], 1.0)
    assert res.initial[0, 1] == pytest.approx(exact, rel=0.05)
    assert np.all(np.abs(res['neutron_weight'] - 1.0) < 0.3)
    # precursors are nearly constant over 20 ms
    c = res['precursor_weight'] / res.initial[:, 1:2]
    assert np.all(np.abs(c - 1.0) < 0.01)
    # delayed weight emitted in the first step = C*(1 - exp(-lambda*dt))
    dw = res['delayed_weight'][:, 0]
    assert dw == pytest.approx(
        res.initial[:, 1] * -np.expm1(-LAM * 0.005), rel=1e-6)


def test_thread_reproducibility(run_in_tmpdir):
    _infinite_model('eigenvalue').run()
    _infinite_model('fixed source', ic='initial_condition.h5'
                    ).export_to_model_xml()
    results = []
    col = openmc.lib.DYNAMIC_COLUMNS.index('wall_time')
    for threads in (1, 3):
        subprocess.run(['openmc', '-s', str(threads)], check=True,
                       stdout=subprocess.DEVNULL)
        with h5py.File('dynamic.h5', 'r') as f:
            results.append(np.delete(f['results'][()], col, axis=2))
    # Banks, weights and populations are bitwise reproducible; the three
    # track-length integrals are OpenMP reductions (summation order differs)
    cols = [c for c in openmc.lib.DYNAMIC_COLUMNS if c != 'wall_time']
    reduced = [cols.index(c) for c in
               ('fission_rate', 'nu_fission_rate', 'neutron_density')]
    exact = [i for i in range(len(cols)) if i not in reduced]
    assert np.array_equal(results[0][..., exact], results[1][..., exact])
    assert np.allclose(results[0][..., reduced], results[1][..., reduced],
                       rtol=1e-12, atol=0.0)
