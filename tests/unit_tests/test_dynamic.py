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


# ---------------------------------------------------------------------------
# Analog fission tallies in dynamic mode (delayed sites that become
# precursors must be counted in nu_bank / n_delayed_bank like any other site)
# ---------------------------------------------------------------------------

# Two delayed groups: group 1 long-lived (all sites become precursors at the
# 5 ms census), group 2 short-lived (most are emitted within the step)
_DG_BETA = (0.02, 0.03)
_DG_LAM = (0.05, 500.0)


def _two_group_model(dynamic=True):
    """Infinite 2-group medium; prompt neutrons are born fast, delayed
    neutrons thermal, so an analog EnergyoutFilter separates them."""
    groups = openmc.mgxs.EnergyGroups([0.0, 0.625, 20.0e6])
    lib = openmc.MGXSLibrary(groups, num_delayed_groups=2)
    xs = openmc.XSdata('fuel2g', groups, num_delayed_groups=2)
    xs.order = 0
    nusf = np.array([0.0, 0.11])
    beta = np.array(_DG_BETA)
    xs.set_total([0.5, 1.2])
    xs.set_absorption([0.01, 0.1])
    xs.set_scatter_matrix(np.array([[[0.44], [0.05]], [[0.0], [1.1]]]))
    xs.set_fission(nusf / 2.43)
    xs.set_prompt_nu_fission((1.0 - beta.sum()) * nusf)
    xs.set_delayed_nu_fission(np.outer(beta, nusf))
    xs.set_chi_prompt([1.0, 0.0])
    xs.set_chi_delayed(np.array([[0.0, 1.0], [0.0, 1.0]]))
    xs.set_decay_rate(list(_DG_LAM))
    xs.set_inverse_velocity([1.0 / 2.0e6, 1.0 / 2.2e5])
    lib.add_xsdata(xs)
    lib.export_to_hdf5('mgxs2g.h5')

    mat = openmc.Material(material_id=1)
    mat.set_density('macro', 1.0)
    mat.add_macroscopic('fuel2g')
    mats = openmc.Materials([mat])
    mats.cross_sections = 'mgxs2g.h5'
    box = openmc.model.RectangularParallelepiped(
        -10, 10, -10, 10, -10, 10, boundary_type='reflective')
    geom = openmc.Geometry([openmc.Cell(fill=mat, region=-box)])
    s = openmc.Settings()
    s.energy_mode = 'multi-group'
    s.run_mode = 'fixed source'
    s.particles = 20000
    s.batches = 10
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box((-10, -10, -10), (10, 10, 10)),
        energy=openmc.stats.Discrete([1.0e6], [1.0]))
    if dynamic:
        s.dynamic = {'times': [0.0, 0.005, 0.01], 'particles': 20000,
                     'precursors': 20000, 'keff': 1.0}
    else:
        # Plain time-dependent fixed source with a cutoff: delayed sites
        # emitted after the cutoff are rejected
        s.cutoff = {'time_neutron': 0.01}
    model = openmc.Model(geom, mats, s)
    model.tallies = _fission_tallies(eout_bins=[0.0, 0.625, 20.0e6],
                                     groups=[1, 2])
    return model


def _fission_tallies(eout_bins, groups):
    eout = openmc.EnergyoutFilter(eout_bins)
    dgf = openmc.DelayedGroupFilter(groups)
    scores = ['nu-fission', 'prompt-nu-fission', 'delayed-nu-fission']
    t = []
    for est in ('analog', 'tracklength'):
        a = openmc.Tally(name=f'{est}-plain')
        a.scores = scores
        a.estimator = est
        b = openmc.Tally(name=f'{est}-dg')
        b.filters = [dgf]
        b.scores = ['delayed-nu-fission']
        b.estimator = est
        t += [a, b]
    c = openmc.Tally(name='analog-eout')
    c.filters = [eout]
    c.scores = scores
    c.estimator = 'analog'
    d = openmc.Tally(name='analog-eout-dg')
    d.filters = [dgf, eout]
    d.scores = ['delayed-nu-fission']
    d.estimator = 'analog'
    return openmc.Tallies(t + [c, d])


def _tally(sp, name, score, **kw):
    t = sp.get_tally(name=name)
    df = t.get_pandas_dataframe()
    df = df[df['score'] == score]
    for k, v in kw.items():
        df = df[df[k] == v]
    return df['mean'].to_numpy(), df['std. dev.'].to_numpy()


def _agree(a, b, nsig=4.0):
    (ma, sa), (mb, sb) = a, b
    z = (ma - mb) / np.sqrt(sa**2 + sb**2)
    assert np.all(np.abs(z) < nsig), (ma, mb, z)


def _check_analog_vs_tracklength(sp, eout_bins, groups, chi_split=None):
    tl = lambda s: _tally(sp, 'tracklength-plain', s)
    an = lambda s: _tally(sp, 'analog-plain', s)
    for s in ('nu-fission', 'prompt-nu-fission', 'delayed-nu-fission'):
        _agree(an(s), tl(s))
    for g in groups:
        _agree(_tally(sp, 'analog-dg', 'delayed-nu-fission', **{'delayedgroup': g}),
               _tally(sp, 'tracklength-dg', 'delayed-nu-fission', **{'delayedgroup': g}))
    # The analog EnergyoutFilter bins must add up to the track-length totals
    for s in ('nu-fission', 'prompt-nu-fission', 'delayed-nu-fission'):
        m, sd = _tally(sp, 'analog-eout', s)
        _agree((m.sum(), np.sqrt((sd**2).sum())), tl(s))
    for g in groups:
        m, sd = _tally(sp, 'analog-eout-dg', 'delayed-nu-fission',
                       **{'delayedgroup': g})
        _agree((m.sum(), np.sqrt((sd**2).sum())),
               _tally(sp, 'tracklength-dg', 'delayed-nu-fission',
                      **{'delayedgroup': g}))
    if chi_split:
        # MG: prompt neutrons fast, delayed thermal. Thermal eout bin of
        # nu-fission = delayed production, fast bin = prompt production
        m, sd = _tally(sp, 'analog-eout', 'nu-fission')
        _agree((m[0], sd[0]), tl('delayed-nu-fission'))
        _agree((m[1], sd[1]), tl('prompt-nu-fission'))
        m, sd = _tally(sp, 'analog-eout', 'delayed-nu-fission')
        assert m[1] == 0.0
        m, sd = _tally(sp, 'analog-eout', 'prompt-nu-fission')
        assert m[0] == 0.0


@pytest.mark.parametrize('dynamic', [True, False],
                         ids=['dynamic', 'time-cutoff'])
def test_analog_fission_tallies_mg(run_in_tmpdir, dynamic):
    model = _two_group_model(dynamic)
    sp_path = model.run()
    with openmc.StatePoint(sp_path) as sp:
        _check_analog_vs_tracklength(sp, [0.0, 0.625, 20.0e6], [1, 2],
                                     chi_split=True)
        # delayed fraction of the production is beta (exact here)
        nf = _tally(sp, 'tracklength-plain', 'nu-fission')[0]
        dnf = _tally(sp, 'analog-plain', 'delayed-nu-fission')[0]
        assert dnf / nf == pytest.approx(sum(_DG_BETA), rel=0.1)


def _ce_model():
    mat = openmc.Material()
    mat.add_nuclide('U235', 1.0e-3)
    mat.add_nuclide('H1', 6.0e-2)
    mat.add_nuclide('O16', 3.0e-2)
    mat.set_density('atom/b-cm', 9.1e-2)
    box = openmc.model.RectangularParallelepiped(
        -10, 10, -10, 10, -10, 10, boundary_type='reflective')
    geom = openmc.Geometry([openmc.Cell(fill=mat, region=-box)])
    s = openmc.Settings()
    s.run_mode = 'fixed source'
    s.particles = 20000
    s.batches = 10
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box((-10, -10, -10), (10, 10, 10)),
        energy=openmc.stats.Watt())
    # keff = 2 makes the k-normalized system strongly subcritical, so a
    # fixed source without initial condition gives short chains
    s.dynamic = {'times': [0.0, 1.0e-4, 1.0e-3], 'particles': 20000,
                 'precursors': 20000, 'keff': 2.0}
    model = openmc.Model(geom, openmc.Materials([mat]), s)
    model.tallies = _fission_tallies(
        eout_bins=[0.0, 1.0e5, 1.0e6, 2.0e7], groups=[1, 2, 3, 4, 5, 6])
    return model


def test_analog_fission_tallies_ce(run_in_tmpdir):
    sp_path = _ce_model().run()
    with openmc.StatePoint(sp_path) as sp:
        _check_analog_vs_tracklength(sp, [0.0, 1.0e5, 1.0e6, 2.0e7],
                                     [1, 2, 3, 4, 5, 6])
        # delayed neutrons are softer than prompt ones: the analog delayed
        # spectrum has a larger share below 1 MeV than the prompt spectrum
        md, _ = _tally(sp, 'analog-eout', 'delayed-nu-fission')
        mp, _ = _tally(sp, 'analog-eout', 'prompt-nu-fission')
        assert md[:2].sum() / md.sum() > mp[:2].sum() / mp.sum()
