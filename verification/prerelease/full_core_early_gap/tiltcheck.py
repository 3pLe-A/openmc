"""Lower-half share: mean of replica shares (used so far) against ratio of mean powers (what the model predicts). Jackknife errors."""
import contextlib, io, json, numpy as np, os
with contextlib.redirect_stdout(io.StringIO()):
    import sys; sys.argv = ['x']; src = open('analyse_j.py').read().split('# fission-matrix model')[0]; exec(src)
Q = json.load(open(H + '/results_fine.json')); O = {}
def halfsum(F):
    f = np.zeros(F.shape[:-1] + (1800,)); f[..., fu] = F; return f.reshape(F.shape[:-1] + (8, 15, 15))[..., :, :7, :].sum((-1, -2, -3))
for c in ('unif', 'rod', 'rod, test I'):
    lo, to = win(halfsum(MC[c])), win(MC[c].sum(-1)); n = len(lo); r = lo.mean(0) / to.mean(0); j = np.array([(lo.sum(0) - lo[i]) / (to.sum(0) - to[i]) for i in range(n)]); s = np.sqrt((n - 1) / n * ((j - j.mean(0))**2).sum(0)); m = (lo / to)
    cc = [np.corrcoef(m[:, w], to[:, w])[0, 1] for w in range(5)]; O[c] = dict(ratio_of_means=r.tolist(), se=s.tolist(), mean_of_ratios=m.mean(0).tolist())
    print(f'{c:12s} mean of shares {np.round(m.mean(0),4)}  ratio of means {np.round(r,4)} +- {np.round(s,4)}  correlation share-power {np.round(cc,2)}')
    if c != 'unif':
        for q in ('2', '3', '5'): f = np.array(Q[q]['lower_half']); e2 = np.hypot(s, Q['3']['lower_err_seed']); print(f'   against {q}x{q}: difference {np.round(r-f,4)} sigma {np.round((r-f)/e2,2)}')
json.dump(O, open(H + '/results_tilt.json', 'w'), indent=1)
for n_ in ('k0', 'k1', 'k1b'): print(n_, 'static share', round(float(half(np.load(f'{OLD}/eig/{n_}/result.npz')['P'])), 4))
v = [float(half(np.load(f)['P'][fu])) for f in fi['out']]; print('static rods out, 4 seeds', np.round(v, 4), 'mean', round(np.mean(v), 4), '+-', round(np.std(v, ddof=1) / 2, 4)); v = [float(half(np.load(f)['P'][fu])) for f in fi['in']]; print('static rods in, 4 seeds', np.round(v, 4))
