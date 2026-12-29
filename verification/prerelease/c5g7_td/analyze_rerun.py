"""Analysis fixed before the rerun. `old` = dry run on the first runs (check of the script only)."""
import glob, json, sys, numpy as np, h5py
src = open('analyze_td4.py').read().split('files = sorted')[0]; exec(src)
old = sys.argv[1:] == ['old']; P0 = dict(k0=k0, err=s0) if old else json.load(open('k0_pooled.json')); kk, ek = P0['k0'], P0['err']
F0r = S['ic']['F0_per_n'] if old else json.load(open('ic2.json'))['F0_per_n']; Q = json.load(open('diag_static3d.json'))
xs = np.array([1/12, 1/6, 1/4, 1/3]); KS = np.array([Q['rod_1_12'][0], S['rod_1_6']['k'][0], Q['rod_1_4'][0], S['rod_1_3']['k'][0]])
def rho(k): a = np.linalg.lstsq(np.c_[xs, xs**2, xs**3], 1 - k/KS, rcond=None)[0]; return a[0]*f + a[1]*f**2 + a[2]*f**3
sol = lambda r: pk.solve(T, lambda s: r[s], bi, li, Lam, pk.equilibrium(bi, li, Lam))[1][:, 0]
def load(c):
    ff = sorted(glob.glob(f'{"prod2d" if old else "rerun3d"}/{c}/j*/dynamic.h5')); return np.concatenate([h5py.File(q)['results'][()][:, :, 7] for q in ff])/F0r
win = lambda a, b: (T[:-1] >= a - 1e-9) & (T[1:] <= b + 1e-9)
def verdict(d, lim, se): return 'PASS' if abs(d) <= lim else ('UNDECIDED' if abs(d) <= 3*se else 'FAIL')
o = dict(k0=[kk, ek]); r = rho(kk); base, up = sol(r), sol(r + ek/kk); z = sol(np.zeros(200) + ek/kk) - 1
X = load('TD4-null' if old else 'null'); n = len(X); o['null'] = dict(replicas=n, windows=[])
for a in range(5):
    s = win(a, a + 1); y = X[:, s].mean(1); se = y.std(ddof=1)/n**.5; t = np.hypot(se, z[s].mean()); d = y.mean() - 1
    v = 'PASS' if abs(d) <= .02 and abs(d) <= 3*t else ('FAIL' if abs(d) > 3*t else 'UNDECIDED'); o['null']['windows'].append(dict(t=[a, a+1], mean=y.mean(), se=se, k0=z[s].mean(), sigma=d/t, verdict=v))
X = load('TD4-1'); n = len(X); o['TD4-1'] = dict(replicas=n, windows=[]); dig = {round(a, 1): (b[0] if b else (c[0] if a <= 2 else None)) for a, b, c in json.load(open('digitised_td4_raw.json'))}
for a, b in [(.2, 1), (1, 1.9), (3.1, 3.9), (4.1, 4.9)]:
    s = win(a, b); tp = np.round(np.arange(round(a*10), round(b*10) + 1)*.1, 1); i = np.round(tp/.025).astype(int); q = (.5*(X[:, i-1] + X[:, i])).mean(1); d = np.mean([dig[t] for t in tp])
    se = q.std(ddof=1)/n**.5; ke = abs((up - base)[s].mean()); t = np.hypot(se, ke); lim = .02*d + .003; y = X[:, s].mean()
    o['TD4-1']['windows'].append(dict(t=[a, b], mc=q.mean(), se=se, k0=ke, nTRACER=d, diff_pct=100*(q.mean()/d - 1), limit_pct=100*lim/d, sigma=(q.mean()-d)/t, verdict=verdict(q.mean()-d, lim, t), mc_over_pk=y/base[s].mean(), pk_ok=bool(abs(y/base[s].mean() - 1) < .1)))
if not old: json.dump(o, open('results_rerun.json', 'w'), indent=1, default=float)
for c in ('null', 'TD4-1'):
    print(c, o[c]['replicas'])
    for q in o[c]['windows']: print('  ', {k: (round(v, 4) if isinstance(v, float) else v) for k, v in q.items()})
