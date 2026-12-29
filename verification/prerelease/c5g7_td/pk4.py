# Post hoc: point kinetics with rod worth at four depths, and TD4-1 / null against k0 choices. Stamped files untouched.
import json, numpy as np
src = open('analyze_td4.py').read().split('files = sorted')[0]; exec(src)
Q = json.load(open('diag_static3d.json')); R = json.load(open('results_TD4.json')); N = json.load(open('results_null3d.json'))
xs = np.array([1/12, 1/6, 1/4, 1/3]); KS = [Q['rod_1_12'], S['rod_1_6']['k'], Q['rod_1_4'], S['rod_1_3']['k']]
kb, sbk = Q['k0b']; W = [(.2,1),(1,1.9),(3.1,3.9),(4.1,4.9)]; w = lambda y: np.array([y[(T[:-1]>=a-1e-9)&(T[1:]<=b+1e-9)].mean() for a, b in W])
sol = lambda rr: pk.solve(T, lambda s: rr[s], bi, li, Lam, pk.equilibrium(bi, li, Lam))[1][:, 0]
def worth(k, x, ks):  # worth relative to rods out, k = value used for rods out
    A = np.c_[x**2, x**3] if len(x) == 2 else np.c_[x, x**2, x**3]; return np.linalg.lstsq(A, 1 - k/np.array([q[0] for q in ks]), rcond=None)[0]
def curve(k, x, ks): a = worth(k, x, ks); return sum(a[i]*f**(i + (2 if len(a)==2 else 1)) for i in range(len(a)))
mc = np.array([q['mc'] for q in R['windows']]); npk = np.array([q['mc_pts']/q['nTRACER'] for q in R['windows']]); nul = np.array([q['mean'] for q in N['windows'][5:9]])
wm = np.average([k0, kb], weights=[s0**-2, sbk**-2]); print('k0', k0, 'k0b', kb, 'diff/sigma', (kb-k0)/np.hypot(s0, sbk), 'weighted', wm)
o = {}
for nm, k in (('k0', k0), ('k0b', kb), ('weighted', wm), ('null-implied', k0 + 8.03e-5)):
    d = 1 - k0/k  # the run divided by k0; if the true value is k, it carried this extra reactivity
    r2, r4 = curve(k, x, K), curve(k, xs, KS); f2, f4 = w(sol(r2 + d)), w(sol(r4 + d)); clean = w(sol(r4)); z = w(sol(np.zeros(200) + d))
    o[nm] = dict(offset_pcm=1e5*d, MC_PK2=(mc/f2).tolist(), MC_PK4=(mc/f4).tolist(), nTR_ratio_corrected=(npk*clean/f4).tolist(), null_corrected=(nul/z).tolist()); print(nm, {a: np.round(b, 4).tolist() for a, b in o[nm].items()})
json.dump(o, open('results_pk4.json', 'w'), indent=1)
