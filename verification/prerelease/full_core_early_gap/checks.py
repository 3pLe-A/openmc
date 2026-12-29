"""Population (4x) and half-step checks of the rod case against the 48 base replicas. Power and tilt, replica errors."""
import contextlib, io, json, sys, numpy as np
sys.argv = ['x']
with contextlib.redirect_stdout(io.StringIO()): exec(open('tiltcheck.py').read())
def loadx(pat, halfstep):
    F = np.concatenate([np.load(f)['F'][..., fu] for f in sorted(glob.glob(H + '/tr/' + pat + '/regions.npz'))]) / float(E['k0']['F0'])
    return .5 * (F[:, 0::2] + F[:, 1::2]) if halfstep else F           # equal halves of every base step
def stat(F):
    lo, to = win(halfsum(F)), win(F.sum(-1)); n = len(lo); r = lo.mean(0) / to.mean(0); j = np.array([(lo.sum(0) - lo[i]) / (to.sum(0) - to[i]) for i in range(n)])
    return to.mean(0), to.std(0, ddof=1) / n**.5, r, np.sqrt((n - 1) / n * ((j - j.mean(0))**2).sum(0)), n, to.std(0, ddof=1) / to.mean(0)
S = {'base': stat(MC['rod']), '4x per step': stat(loadx('rod_N8000_h0_s13??', 0)), 'half step': stat(loadx('rod_N2000_h1_s14??', 1))}; b = S['base']; O = {}
M5 = Q['5']; w = 0; ws = 0
for n, s in S.items():
    e = np.hypot(s[1] / s[0], b[1] / b[0]); d = s[0] / b[0] - 1; et = np.hypot(s[3], b[3]); O[n] = dict(n=s[4], power=s[0].tolist(), se=s[1].tolist(), tilt=s[2].tolist(), tilt_se=s[3].tolist(), spread=s[5].tolist())
    print(f'{n:12s} n={s[4]} power {np.round(s[0],3)} +- {np.round(s[1],3)} spread {np.round(s[5],3)}\n     tilt {np.round(s[2],4)} +- {np.round(s[3],4)}  tilt - 5x5 model, sigma {np.round((s[2]-M5["lower_half"])/s[3],1)}')
    if n != 'base': print(f'     against base: power % {np.round(100*d,1)} +- {np.round(100*e,1)} sigma {np.round(d/e,2)};  tilt {np.round(s[2]-b[2],4)} sigma {np.round((s[2]-b[2])/et,2)}'); O[n].update(rel=d.tolist(), rel_se=e.tolist())
# all rod replicas together against PK and the finest model
W = [1 / s[1]**2 for s in S.values()]; p = sum(a * s[0] for a, s in zip(W, S.values())) / sum(W); ps = sum(W)**-.5; W = [1 / s[3]**2 for s in S.values()]; tt = sum(a * s[2] for a, s in zip(W, S.values())) / sum(W); ts = sum(W)**-.5
P = np.array(R['gap rod']['pk']) if 'gap rod' in R else win(PK['rod']()); f = np.array(M5['power']); ek = np.array(M5['err_k']); es = np.array(Q['3']['err_seed'])
kpk = np.abs(np.array(R['gap rod']['pk_change_per_k_se'])) if 'gap rod' in R else 0
print('all rod runs: power', np.round(p, 3), '+-', np.round(ps, 3), '\n  gap to PK %', np.round(100 * (p / P - 1), 1), '+-', np.round(100 * np.hypot(ps / P, p / P * kpk), 1), '\n  against 5x5 model %', np.round(100 * (p / f - 1), 1), 'sigma', np.round((p - f) / np.sqrt(ps**2 + ek**2 + es**2), 2), '\n  tilt', np.round(tt, 4), '+-', np.round(ts, 4), 'minus model', np.round(tt - M5['lower_half'], 4), 'sigma', np.round((tt - M5['lower_half']) / np.hypot(ts, Q['3']['lower_err_seed']), 2))
O['all'] = dict(power=p.tolist(), se=ps.tolist(), gap=(p / P - 1).tolist(), gap_se=np.hypot(ps / P, p / P * kpk).tolist(), tilt=tt.tolist(), tilt_se=ts.tolist()); json.dump(O, open(H + '/results_checks.json', 'w'), indent=1)
