"""Regression test for dynamic (time-dependent) Monte Carlo in MG mode.

A small one-group, one-delayed-group slab is run as a transient starting from
an external source at t=0: neutrons are censused at every step, delayed
neutrons born after the census time become precursors, precursors decay by
forced decay, and both populations are combed. A tally with a TimeFilter
(normalized by the initial population) is compared with reference results.
"""
import numpy as np
import openmc
import pytest

from tests.testing_harness import PyAPITestHarness


@pytest.fixture
def dynamic_model():
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    lib = openmc.MGXSLibrary(groups, num_delayed_groups=1)
    xs = openmc.XSdata('fuel', groups, num_delayed_groups=1)
    xs.order = 0
    xs.set_total([0.5])
    xs.set_absorption([0.1])
    xs.set_scatter_matrix(np.array([[[0.4]]]))
    xs.set_fission([0.04])
    xs.set_nu_fission([0.1])
    xs.set_chi([1.0])
    xs.set_beta([0.05])
    xs.set_decay_rate([50.0])
    xs.set_inverse_velocity([1.0e-3])
    lib.add_xsdata(xs)
    lib.export_to_hdf5('mgxs.h5')

    mat = openmc.Material()
    mat.set_density('macro', 1.0)
    mat.add_macroscopic('fuel')
    model = openmc.Model()
    model.materials = openmc.Materials([mat])
    model.materials.cross_sections = 'mgxs.h5'
    box = openmc.model.RectangularParallelepiped(
        -10, 10, -10, 10, -10, 10, boundary_type='vacuum')
    model.geometry = openmc.Geometry([openmc.Cell(fill=mat, region=-box)])

    s = openmc.Settings()
    s.energy_mode = 'multi-group'
    s.run_mode = 'fixed source'
    s.particles = 500
    s.batches = 3
    s.source = openmc.IndependentSource(space=openmc.stats.Point())
    s.dynamic = {'times': [0.0, 0.01, 0.02, 0.04, 0.08],
                 'particles': 500, 'precursors': 300}
    model.settings = s

    tally = openmc.Tally()
    tally.filters = [openmc.TimeFilter([0.0, 0.01, 0.02, 0.04, 0.08])]
    tally.scores = ['flux', 'fission']
    model.tallies = openmc.Tallies([tally])
    return model


def test_dynamic_mg(dynamic_model):
    harness = PyAPITestHarness('statepoint.3.h5', dynamic_model)
    harness.main()
