"""Multi-channel COMSOL model against the finite-volume reference and the
analytic steady state. usage: comsol_verify.py NCH"""
import json, sys, time
import numpy as np, channels_fd as cf
from channels_comsol import ComsolChannels
n = int(sys.argv[1]); rng = np.random.default_rng(1)
t = time.time(); C = ComsolChannels(n, mph_file=f'channels_{n}.mph'); out = dict(n=n, build_s=time.time() - t, version=C.version, elements=C.nel)
print(out, flush=True)
q0 = 1.8e4 * rng.uniform(.05, 2.5, n)             # strongly different neighbours: tests that channels do not mix
F = cf.Channels(nf=160, ng=4, nc=32); F.reset(q0); t = time.time(); C.reset(q0); out['reset_s'] = time.time() - t
A = cf.analytic_fuel_avg(q0); out['steady_err_K'] = float(abs(C.fuel_avg() - A).max()); out['fd_steady_err_K'] = float(abs(F.fuel_avg() - A).max())
print(out, flush=True); err = []; w = []
for k in range(8):
    q = q0 * rng.uniform(.3, 5, n); dt = [.002, .01, .02, .02][k % 4]
    t = time.time(); C.advance(dt, q); w.append(time.time() - t); F.advance(dt, q, nsub=400)
    err.append(float(abs(C.fuel_avg() - F.fuel_avg()).max()))
rise = float(abs(F.fuel_avg() - A).max())
out.update(max_err_K=err, advance_s=w, largest_change_K=rise); print(json.dumps(out)); json.dump(out, open(f'comsol_verify_{n}.json', 'w'), indent=1); C.close()
