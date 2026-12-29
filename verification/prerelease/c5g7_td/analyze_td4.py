"""TD4-1 (3D): OpenMC against published nTRACER curve and point kinetics. See ACCEPTANCE_H_TD4.md."""
import glob, json, os, sys
import numpy as np, h5py
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.expandvars('$OPENMC_TD_ROOT/basic')]
import pk
from c5g7 import D
S = json.load(open(H + '/static_3d.json')); k0, s0 = S['k0']['k']; F0 = S['ic']['F0_per_n']; T = np.arange(201) * .025
beta = 1 - S['prompt']['k'][0] / k0; sb = np.hypot(s0, S['prompt']['k'][1]) / k0; Lam = (k0 / S['alpha']['k'][0] - 1) / 600.
FR = np.array([.55, .1, .2, .15]); bi = D['beta'] @ FR; bi = bi / bi.sum() * beta; li = (D['lam'] * D['beta']) @ FR / (D['beta'] @ FR)
x = np.array([1/6, 1/3]); K = [S['rod_1_6']['k'], S['rod_1_3']['k']]
tm = T[:-1] + .0125; f = np.where(tm < 2, tm / 6, np.where(tm < 4, (4 - tm) / 6, 0.))
def pkc(k0_, ks, b=1.):
    a = np.linalg.solve(np.c_[x**2, x**3], [1 - k0_ / k for k in ks]); r = a[0] * f**2 + a[1] * f**3
    return pk.solve(T, lambda s: r[s], bi * b, li, Lam, pk.equilibrium(bi * b, li, Lam))[1][:, 0], r
ks = [k[0] for k in K]; p, r = pkc(k0, ks)
var = [pkc(k0 + s0, ks)[0] - p, pkc(k0, [ks[0] + K[0][1], ks[1]])[0] - p, pkc(k0, [ks[0], ks[1] + K[1][1]])[0] - p, pkc(k0, ks, 1 + sb / beta)[0] - p]
files = sorted(glob.glob(H + '/prod2d/TD4-1/j*/dynamic.h5')); X = []; w = 0
for q in files:
    with h5py.File(q) as h: y = h['results'][()]; X.append(y[:, :, 7]); w += y[:, :, 12].sum()
F = np.concatenate(X) / F0; n = len(F); m, e = F.mean(0), F.std(0, ddof=1) / n**.5
dig = {round(a, 1): (b[0] if b else (c[0] if a <= 2 else None)) for a, b, c in json.load(open(H + '/digitised_td4_raw.json'))}
out = dict(replicas=n, jobs=len(files), core_h=w / 3600, k0=[k0, s0], beta=[beta, sb], Lambda=Lam, rod_worth_dollar={'1/6': (1 - k0 / ks[0]) / beta, '1/3': (1 - k0 / ks[1]) / beta}, windows=[])
for a, b in [(.2, 1), (1, 1.9), (3.1, 3.9), (4.1, 4.9)]:
    s = (T[:-1] >= a - 1e-9) & (T[1:] <= b + 1e-9); y = F[:, s].mean(1); g = p[s].mean(); sg = sum(v[s].mean()**2 for v in var)**.5; dk = abs(var[0][s].mean())
    tp = np.round(np.arange(round(a * 10), round(b * 10) + 1) * .1, 1); i = np.round(tp / .025).astype(int); z = (.5 * (F[:, i - 1] + F[:, i])).mean(1); d = np.mean([dig[t] for t in tp])
    se = np.hypot(z.std(ddof=1) / n**.5, dk); diff = z.mean() - d; lim = max(3 * se, .02 * d + .003)
    out['windows'].append({k: float(v) if not isinstance(v, (list, bool)) else v for k, v in dict(t=[a, b], mc=y.mean(), err=y.std(ddof=1) / n**.5, err_k0=dk, pk=g, err_pk=sg, mc_over_pk=y.mean() / g, pk_ok=bool(abs(y.mean() / g - 1) < .1), mc_pts=z.mean(), nTRACER=d, diff=diff, limit=lim, nT_ok=bool(abs(diff) < lim)).items()})
json.dump(dict(out, t=tm.tolist(), F=m.tolist(), F_err=e.tolist(), pk=p.tolist()), open(H + '/results_TD4.json', 'w'), indent=1); print(json.dumps(out, indent=1))
fig, ax = plt.subplots(figsize=(8, 4.8)); ax.fill_between(tm, m - 2 * e, m + 2 * e, alpha=.3, lw=0, color='#2a78d6'); ax.plot(tm, m, color='#2a78d6', label=f'OpenMC dynamic, {n} replicas (band 2σ)'); ax.plot(tm, p, '--', color='#52514e', label='point kinetics, static OpenMC data')
q = [(t, v) for t, v in dig.items() if v is not None and t <= 5]; ax.plot(*zip(*q), 'o', ms=4, mfc='none', color='#eb6834', label='nTRACER (read off figure)'); ax.set(xlabel='time [s]', ylabel='fission rate / initial', title='TD4-1'); ax.legend(); fig.tight_layout(); fig.savefig(H + '/H_TD4-1.png', dpi=150)
