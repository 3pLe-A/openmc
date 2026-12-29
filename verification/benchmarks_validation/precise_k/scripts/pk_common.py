"""Shared helpers for the high-statistics k-eigenvalue runs (precise_k/).

Cases: the five ICSBEP fast assemblies of the Rossi-alpha study and the
continuous-energy PWR pin cell of verification case V4 at three boron
states (1000 ppm = k0, 950 ppm and 1050 ppm = k1 of the +/-50 ppm steps).

Everything is driven by environment variables so that the V4 module (which
parses sys.argv at import time) can be imported safely.
"""
import os
import subprocess
import sys
import time

import numpy as np
import openmc

HERE = os.path.dirname(os.path.abspath(__file__))
BV = os.path.expandvars('$OPENMC_TD_ROOT/benchmarks_validation')
VER = os.path.expandvars('$OPENMC_TD_ROOT/basic')
WORK = os.path.join(BV, 'precise_k')
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))

sys.path.insert(0, os.path.join(BV, 'scripts'))
import rossi_alpha as R  # noqa: E402

_argv = sys.argv
sys.argv = sys.argv[:1]
sys.path.insert(0, VER)
import v4_ce_pincell as V4  # noqa: E402
sys.argv = _argv

ICSBEP = list(R.CASES)                       # godiva ... flattop23
PIN = {'pin_1000ppm': 1000.0, 'pin_950ppm': 950.0, 'pin_1050ppm': 1050.0}
ALL = ICSBEP + list(PIN)

# 8 independent seeds (primes), none used before (IFP runs: default seed 1,
# earlier precise-k runs: 7919, pulses: default)
SEEDS = [104729, 130363, 224737, 350377, 479909, 611953, 746773, 882377]


def build(case):
    if case in R.CASES:
        return R.load(case)
    return V4.build_model('eigen', PIN[case])


def entropy_mesh(model, case, n=16):
    if case in PIN:
        ll, ur = (-0.63, -0.63, -10.0), (0.63, 0.63, 10.0)
        dim = (8, 8, 16)
    else:
        bb = model.geometry.bounding_box
        ll, ur = np.asarray(bb.lower_left), np.asarray(bb.upper_right)
        if not (np.all(np.isfinite(ll)) and np.all(np.isfinite(ur))):
            raise RuntimeError(f'{case}: unbounded geometry, set mesh by hand')
        dim = (n, n, n)
    m = openmc.RegularMesh()
    m.lower_left, m.upper_right, m.dimension = ll, ur, dim
    return m


def setup(case, d, particles, inactive, batches, seed, entropy=True):
    os.makedirs(d, exist_ok=True)
    m = build(case)
    s = m.settings
    s.run_mode = 'eigenvalue'
    s.particles, s.inactive, s.batches = particles, inactive, batches
    s.seed = seed
    s.output = {'tallies': False, 'summary': False}
    s.sourcepoint = {'write': False}
    if entropy:
        s.entropy_mesh = entropy_mesh(m, case)
    m.tallies = openmc.Tallies()
    m.export_to_model_xml(os.path.join(d, 'model.xml'))
    return os.path.join(d, f'statepoint.{batches}.h5')


def run(d):
    t = time.time()
    with open(os.path.join(d, 'out.txt'), 'w') as fh:
        subprocess.run(['openmc', '-s', str(THREADS)], cwd=d, check=True,
                       stdout=fh, stderr=subprocess.STDOUT)
    return time.time() - t


def rate_from_out(d):
    act = ina = None
    for line in open(os.path.join(d, 'out.txt')):
        if 'Calculation Rate (active)' in line:
            act = float(line.split('=')[1].split()[0])
        if 'Calculation Rate (inactive)' in line:
            ina = float(line.split('=')[1].split()[0])
    return ina, act
