# Post hoc: constant reactivity offset implied by the 3D null (fit per replica, errors from the replica spread)
import re, json, numpy as np
src = open('null3d_an.py').read().split("for a, e in")[0]; exec(src)
sig = s0 / k0; t = slice(0, 200)
def fit(cols):
    A = np.stack(cols, 1); c = np.linalg.lstsq(A, (X - 1).T, rcond=None)[0]; return c.mean(1), c.std(1, ddof=1) / n**.5
one = np.ones(200); m, e = fit([p]); m2, e2 = fit([p, one])
r = dict(sigma_k0_pcm=sig*1e5, offset_only_pcm=m[0]*sig*1e5, err=e[0]*sig*1e5, with_scale_pcm=m2[0]*sig*1e5, err2=e2[0]*sig*1e5, scale=m2[1], scale_err=e2[1], dk_equiv=m[0]*s0)
print(r); json.dump(r, open('results_null3d_fit.json','w'), indent=1)
