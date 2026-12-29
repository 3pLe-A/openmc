import glob, h5py, json, numpy as np
S = json.load(open('static_3d.json')); F0 = S['ic']['F0_per_n']
def L(c): return np.concatenate([h5py.File(f)['results'][()][:, :, 7] for f in sorted(glob.glob(f'prod2d/{c}/j*/dynamic.h5'))]) / F0
X = L('TD4-null'); n = len(X); T = np.arange(201) * .025; o = dict(n=n, windows=[])
import sys, os; sys.path[:0] = [os.path.expandvars('$OPENMC_TD_ROOT/basic')]
import pk; from c5g7 import D
k0, s0 = S['k0']['k']; b = 1 - S['prompt']['k'][0] / k0; FR = np.array([.55, .1, .2, .15]); bi = D['beta'] @ FR; li = (D['lam'] * D['beta']) @ FR / bi; bi = bi / bi.sum() * b
p = pk.solve(T, lambda s: s0 / k0, bi, li, (k0 / S['alpha']['k'][0] - 1) / 600, pk.equilibrium(bi, li, (k0 / S['alpha']['k'][0] - 1) / 600))[1][:, 0] - 1
for a, e in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (.2, 1), (1, 1.9), (3.1, 3.9), (4.1, 4.9), (0, 5)]:
    s = (T[:-1] >= a - 1e-9) & (T[1:] <= e + 1e-9); y = X[:, s].mean(1); se = y.std(ddof=1) / n**.5; dk = p[s].mean()
    o['windows'].append(dict(t=[a, e], mean=y.mean(), se=se, k0_err=dk, sigma=(y.mean() - 1) / np.hypot(se, dk)))
json.dump(o, open('results_null3d.json', 'w'), indent=1)
for w in o['windows']: print({k: (np.round(v, 4).tolist()) for k, v in w.items()})
