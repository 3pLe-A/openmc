"""Eigenvalue cases for the bitwise before/after check (Task A).
usage: python bitwise.py <outdir>   (runs with whatever libopenmc is installed)"""
import sys, os, glob
import numpy as np
import openmc, openmc.examples
sys.path.insert(0, os.path.expandvars('$OPENMC_SRC/tests/unit_tests'))
import test_dynamic as T

out = os.path.abspath(sys.argv[1])
def tallies(eout, groups):
    t = T._fission_tallies(eout, groups)
    m = openmc.Tally(name='flux-mesh'); mesh = openmc.RegularMesh()
    return t

cases = {}
m = openmc.examples.pwr_pin_cell(); m.settings.particles = 5000
m.settings.batches = 30; m.settings.inactive = 10
m.tallies = T._fission_tallies([0.0, 1e5, 1e6, 2e7], [1, 2, 3, 4, 5, 6])
cases['ce_pin'] = m
m = openmc.examples.pwr_assembly(); m.settings.particles = 5000
m.settings.batches = 25; m.settings.inactive = 5
m.tallies = T._fission_tallies([0.0, 1e5, 1e6, 2e7], [1, 2, 3, 4, 5, 6])
cases['ce_assembly'] = m
for name, m in cases.items():
    d = os.path.join(out, name); os.makedirs(d, exist_ok=True); os.chdir(d)
    m.run(threads=int(os.environ.get("NT", 24)), output=False, openmc_exec=os.environ.get("OEXEC", "openmc"))
d = os.path.join(out, 'mg_2g'); os.makedirs(d, exist_ok=True); os.chdir(d)
m = T._two_group_model(dynamic=False)
m.settings.run_mode = 'eigenvalue'; m.settings.cutoff = {}
m.settings.batches = 30; m.settings.inactive = 10; m.settings.particles = 20000
m.run(threads=int(os.environ.get("NT", 24)), output=False, openmc_exec=os.environ.get("OEXEC", "openmc"))
print('done')
