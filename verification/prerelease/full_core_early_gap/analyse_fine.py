"""Region-size study of the fission-matrix model against OpenMC (rod case), test of Amendment 2. usage: analyse_fine.py [pilot]"""
import json, sys; from fmk import *; sys.path.insert(0, OLD); import core, h5py
PIL = sys.argv[1:] == ['pilot']; R = json.load(open(H + '/results_J.json')); k1, k1s, kd = R['k_out']['mean'], R['k_out']['se'], .9816790193915018
E = {n: dict(np.load(f'{OLD}/eig/{n}/result.npz')) for n in ('k0', 'k1')}; e = E['k1']; Lam = float(e['Lambda'][0]); fu0 = e['fuelled']
t = np.concatenate([np.arange(0, 20, 5), np.arange(20, 101, 10)]) * 1e-3; dt = np.diff(t); av = lambda f, a, b: (f[a:b].T * dt[a:b]).T.sum(0) / dt[a:b].sum(); WI = [(0, 1), (0, 4), (4, 7), (7, 12), (0, 12)]
pc = h5py.File(OLD + '/eig/ic/initial_condition.h5')['precursors'][:]; h = 7.5 * core.PITCH
def model(files, n, k, shape='bank'):
    m = FM(files, e['beta_i'], e['lam_i'], k, Lam); N = 15 * n; ix, iy = (((pc[a] + h) / core.PITCH * n).astype(int).clip(0, N - 1) for a in 'xy')
    b = np.bincount(iy * N + ix, weights=pc['wgt'], minlength=N * N)[m.fu]; b /= b.sum(); worth = float(m.adj @ b / (m.adj @ m.phi)); b = m.phi if shape == 'mode' else b
    z = [np.load(f) for f in files]; F0 = kd * sum(x['fis'].sum() for x in z) / sum(x['nu'].sum() for x in z); F = m.run(t, kd, b, 40) / F0; m._lu.clear(); row = m.fu // N / n
    lost = float(1 - pc['wgt'][np.isin(iy * N + ix, m.fu)].sum() / pc['wgt'].sum()); return np.array([av(F, *w).sum() for w in WI]), np.array([(lambda a: a[row < 7].sum() / a.sum())(av(F, *w)) for w in WI]), worth, m.k, lost
O = {}
def one(n, tag):
    fs = sorted(glob.glob(H + ('/pilot/eig/fine_out_s1' if PIL else '/eig/fine_out_s8?') + f'/fm{n}.npz')); p, l, w, km, lost = model(fs, n, k1); pk_ = model(fs, n, k1 + k1s)[0]
    s = [model([f], n, k1) for f in fs] if len(fs) > 1 and n < 5 else [(p, l)]; sp = np.std([a[0] for a in s], 0, ddof=1) / len(s)**.5 if len(s) > 1 else 0 * p; sl_ = np.std([a[1] for a in s], 0, ddof=1) / len(s)**.5 if len(s) > 1 else 0 * l
    O[n] = dict(power=p.tolist(), lower_half=l.tolist(), worth=w, k_matrix=km, err_k=(pk_ - p).tolist(), err_seed=sp.tolist(), lower_err_seed=sl_.tolist(), mode=model(fs, n, k1, 'mode')[0].tolist()); print(f'{n}x{n}: k {km:.5f} worth {w:.4f} power {np.round(p,3)} lower half {np.round(l,4)}  k error {np.round(pk_-p,3)} seed error {np.round(sp,3)} lower {np.round(sl_,4)}  outside {lost:.1e}', flush=True)
for n in (2, 3) if PIL else (2, 3, 5): one(n, '')
if not PIL:
    g = R['gap rod']; T = R['tilt rod']; x, s = np.array(g['mc']), np.array(g['mc_se']); PKr = np.array(g['pk']); A = R['fm actual starting file']; print('1x1 (8 layers)', np.round(A['power'], 3)); q = O[5]
    er = np.sqrt(s**2 + np.array(q['err_k'])**2 + np.array(O[3]['err_seed'])**2); z = (x - q['power']) / er; zt = (np.array(T['mc']) - q['lower_half']) / np.hypot(T['se'], O[3]['lower_err_seed'])
    print('PK', np.round(PKr, 3)); print('OpenMC', np.round(x, 3), '+-', np.round(s, 3)); print('5x5 gap to PK %', np.round(100 * (np.array(q['power']) / PKr - 1), 1), ' OpenMC gap %', np.round(100 * (x / PKr - 1), 1)); print('no spatial effect: 5x5/PK-1 %', np.round(100 * (np.array(q['mode']) / PKr - 1), 1))
    print('OpenMC / 5x5 - 1 %', np.round(100 * (x / q['power'] - 1), 1), '+-', np.round(100 * er / q['power'], 1), 'sigma', np.round(z, 2)); print('lower half OpenMC', np.round(T['mc'], 4), 'sigma', np.round(zt, 2)); v = dict(power_0_5=z[0], A=z[1], B=z[4], tilt_0_5=zt[0]); print('test', {a: (round(float(b), 2), bool(abs(b) < 2.5)) for a, b in v.items()})
    O['test_sigma'] = {a: float(b) for a, b in v.items()}; O['sigma_power'] = z.tolist(); O['sigma_tilt'] = zt.tolist(); json.dump({str(a): b for a, b in O.items()}, open(H + '/results_fine.json', 'w'), indent=1)
