# first runs (N as run, old start) corrected only for the change to the pooled k0
import contextlib, io, sys, json, numpy as np
sys.argv=['x']
with contextlib.redirect_stdout(io.StringIO()): exec(open('analyze_rerun.py').read())
d = 1 - k0/kk; zz = sol(np.zeros(200) + d); r4 = sol(rho(kk) + d); c = sol(rho(kk))
N = json.load(open('results_null3d.json'))['windows'][:5]; print('offset pcm', 1e5*d)
print('null first run, k0 corrected', [round(w['mean']/zz[win(*w['t'])].mean(), 4) for w in N])
R = json.load(open('results_TD4.json'))['windows']; print('TD4-1/nTRACER first run, k0 corrected', [round(w['mc_pts']/w['nTRACER']*c[win(*w['t'])].mean()/r4[win(*w['t'])].mean(), 4) for w in R])
