"""Verification of the COMSOL fuel-pin backend (no OpenMC):
steady profile vs analytic, a prescribed power history (2*q0 step on the
transient's census grid) vs the fine FD reference, mesh and time-step
convergence, wall time per advance. Saves fuel_pin.mph.
usage: python comsol_verify.py [quick]"""
import json
import sys
import time

import numpy as np

import thermal_fd as th
from comsol_backend import ComsolBackend
# same constants as d_feedback.py (this env has no OpenMC)
Q0, SC = 2.0e4, 0.2
TIMES = np.unique(np.concatenate([np.linspace(0, 0.005, 11),
                                  np.linspace(0.005, 0.05, 19)]))
out = {}


def history(b):
    b.reset(Q0, SC)
    Ts, walls = [b.fuel_avg()], []
    for t0, t1 in zip(TIMES[:-1], TIMES[1:]):
        b.advance(t1 - t0, 2 * Q0)
        walls.append(b.last_wall_s)
        Ts.append(b.fuel_avg())
    return np.array(Ts), walls


ref = th.Pin(nf=320, nc=64, rhocp_scale=SC)
ref.steady(Q0)
Tref = [ref.fuel_avg()]
for t0, t1 in zip(TIMES[:-1], TIMES[1:]):
    ref.advance(t1 - t0, 2 * Q0, nsub=400, theta=0.5)
    Tref.append(ref.fuel_avg())
Tref = np.array(Tref)

configs = [('nf40_o2', dict(nf='40', nc='8', order='2'))]
if 'quick' not in sys.argv:
    configs += [('nf20_o2', dict(nf='20', nc='4', order='2')),
                ('nf80_o2', dict(nf='80', nc='16', order='2')),
                ('nf40_o1', dict(nf='40', nc='8', order='1')),
                ('nf40_o2_rtol1e-4', dict(nf='40', nc='8', order='2', rtol='1e-4'))]
import mph
client = mph.start(cores=2)
b = None
for name, kw in configs:
    t = time.time()
    b = ComsolBackend(cores='2', mph_file=f'fuel_pin_{name}.mph', client=client, **kw)
    build = time.time() - t
    b.reset(Q0, SC)
    r, T = b.profile()
    ex = th.analytic_steady(r, Q0)
    Ts, walls = history(b)
    out[name] = {'build_wall_s': build, 'version': b.version,
                 'steady_Tf_avg': float(Ts[0]),
                 'steady_Tf_avg_exact': th.analytic_fuel_avg(Q0),
                 'steady_max_abs_err_K': float(np.max(np.abs(T - ex))),
                 'step_Tf': Ts.tolist(), 'step_Tf_ref_fd_fine': Tref.tolist(),
                 'step_max_abs_diff_vs_fd_K': float(np.max(np.abs(Ts - Tref))),
                 'advance_wall_s_median': float(np.median(walls)),
                 'advance_wall_s_max': float(np.max(walls))}
    print(name, json.dumps({k: v for k, v in out[name].items()
                            if not isinstance(v, list)}), flush=True)
    b.save()
    b.close()
json.dump(out, open('comsol_verify.json', 'w'), indent=1)
