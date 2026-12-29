"""Test I, no-feedback runs (10 replicas, 0-0.3 s): rows as judged against settled k values and against the 3x3 matrix model.
Added after all results were seen; no prediction was written for it."""
import contextlib, io, glob, json, sys, numpy as np
sys.argv = ['x']
with contextlib.redirect_stdout(io.StringIO()): exec(open('analyse_fine.py').read().split('O = {}')[0]); exec(open('analyse_j.py').read().split('# k from seeds')[0].replace('import pk, core', 'import pk'))
R = json.load(open(H + '/results_J.json')); c = json.load(open(OLD + '/tr/off_fd_s301/cfg.json')); t = np.array(c['times']); dt = np.diff(t)
X = np.concatenate([np.load(f)['F'][..., fu].sum(-1) for f in sorted(glob.glob(OLD + '/tr/off_fd_s???/regions.npz'))]) / c['F0']; W = {'0-0.1': (0, .1), '0.1-0.2': (.1, .2), '0.2-0.3': (.2, .3)}
def w3(f):
    o = []
    for a, b in W.values(): m = (t[:-1] >= a - 1e-9) & (t[1:] <= b + 1e-9); o.append((f[..., m] * dt[m]).sum(-1) / dt[m].sum())
    return np.stack(o, -1)
x, s = ms(w3(X)); e = E['k1']; amp = float(E['k1']['F0'] / E['k0']['F0']); pkw = lambda k: w3(amp * pk.solve(t, lambda i: 1 - kd0 / k, e['beta_i'], e['lam_i'], Lam)[1][:, 0])
kn, ks = R['k_out']['mean'], np.hypot(R['k_out']['se'], R['k_in']['se']); O = dict(windows=list(W), openmc=x.tolist(), se=s.tolist()); print('OpenMC', np.round(x, 2), '+-', np.round(s, 2), 'n', len(X))
for n, k, dk in (('judged', float(E['k1']['k'][0]), float(E['k1']['k'][1])), ('settled', kn, ks)):
    p = pkw(k); d = pkw(k + dk) - p; z = (x - p) / np.hypot(s, d); O['pk_' + n] = dict(k=k, power=p.tolist(), err=d.tolist(), sigma=z.tolist()); print(f'PK {n:8s} k {k:.5f} rod {1e5*(1-kd0/k):.0f} pcm power {np.round(p,2)} +- {np.round(d,2)} OpenMC/PK-1 % {np.round(100*(x/p-1),1)} sigma {np.round(z,1)}')
def fm(k):
    m = FM(fs, e['beta_i'], e['lam_i'], k, Lam); N = 45; ix, iy = (((pc[a] + h) / core.PITCH * 3).astype(int).clip(0, N - 1) for a in 'xy'); b = np.bincount(iy * N + ix, weights=pc['wgt'], minlength=N * N)[m.fu]; b /= b.sum()
    z = [np.load(f) for f in fs]; F0 = kd * sum(q['fis'].sum() for q in z) / sum(q['nu'].sum() for q in z); r = w3(m.run(t, kd, b, 40).sum(1) / F0); m._lu.clear(); return r
fs = sorted(glob.glob(H + '/eig/fine_out_s8?/fm3.npz')); assert len(fs) == 2; p = fm(kn); d = fm(kn + ks) - p; z = (x - p) / np.hypot(s, d); O['matrix_3x3'] = dict(power=p.tolist(), err=d.tolist(), sigma=z.tolist())
print(f'matrix 3x3 power {np.round(p,2)} +- {np.round(d,2)} OpenMC/matrix-1 % {np.round(100*(x/p-1),1)} sigma {np.round(z,1)}'); json.dump(O, open(H + '/results_late.json', 'w'), indent=1)
