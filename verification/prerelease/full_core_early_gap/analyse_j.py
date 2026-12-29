"""Early gap: judge the runs against PREDICTIONS_J.md. usage: analyse_j.py [pilot]"""
import glob, json, os, sys
import numpy as np, h5py
from fmk import FM, OLD, H
sys.path.insert(0, OLD); sys.path.insert(0, os.path.expandvars('$OPENMC_TD_ROOT/basic')); import pk, core
PILOT = sys.argv[1:] == ['pilot']
E = {n: dict(np.load(f'{OLD}/eig/{n}/result.npz')) for n in ('k0', 'k1')}; fu = E['k0']['fuelled']; kd0 = float(E['k0']['k'][0]); RHO = 590e-5
t = np.concatenate([np.arange(0, 20, 5), np.arange(20, 101, 10)]) * 1e-3; dt = np.diff(t); y = np.arange(15) - 7.
WN = {'0-5 ms': (0, .005), 'A 0-20 ms': (0, .02), '20-50 ms': (.02, .05), '50-100 ms': (.05, .1), 'B 0-100 ms': (0, .1)}
def win(f, ax=-1):
    f = np.moveaxis(f, ax, -1); o = []
    for a, b in WN.values():
        m = (t[:-1] >= a - 1e-9) & (t[1:] <= b + 1e-9); o.append((f[..., m] * dt[m]).sum(-1) / dt[m].sum())
    return np.stack(o, -1)
def half(reg):   # share of the lower core half, last axis = regions
    f = np.zeros(reg.shape[:-1] + (1800,)); f[..., fu] = reg; f = f.reshape(reg.shape[:-1] + (8, 15, 15)); return f[..., :, :7, :].sum((-1, -2, -3)) / reg.sum(-1)
ms = lambda x: (x.mean(0), x.std(0, ddof=1) / len(x)**.5); R = {}
def load(pat):
    fs = sorted(glob.glob(pat)); return (np.concatenate([np.load(f)['F'][:, :12][..., fu] for f in fs]) / float(E['k0']['F0'])) if fs else None
MC = {'unif': load(H + '/tr/unif_N2000_h0_s11??/regions.npz'), 'rod': load(H + '/tr/rod_N2000_h0_s12??/regions.npz'), 'rod, test I': load(OLD + '/tr/off_fd_s???/regions.npz')}
# k from seeds
fi = {s: sorted(glob.glob(H + ('/pilot' if PILOT else '') + f'/eig/fm_{s}_s*/fm.npz')) for s in ('in', 'out')}
k = {}
for s, old in (('in', [E['k0']['k'][0]]), ('out', [0.98770])):
    v = np.array([np.load(f)['k'] for f in fi[s]]).reshape(-1, 2); n = len(v); k[s] = (v[:, 0].mean(), v[:, 0].std(ddof=1) / n**.5) if n > 1 else (old[0], 1e-4)
    R['k_' + s] = dict(seeds=v[:, 0].tolist(), openmc_err=v[:, 1].tolist(), mean=k[s][0], se=k[s][1], old=float(old[0])); print('k', s, R['k_' + s])
def pkr(rho, e, amp=1., bs=1., Ls=1.): return amp * pk.solve(t, lambda s: rho, e['beta_i'] * bs, e['lam_i'], float(e['Lambda'][0]) * Ls)[1][:, 0]
kdu = kd0 * (1 - RHO); amp = float(E['k1']['F0'] / E['k0']['F0'])
PK = {'unif': lambda dk=0., **q: pkr(1 - kdu / (k['in'][0] + dk), E['k0'], **q), 'rod': lambda dk=0., **q: pkr(1 - kd0 / (k['out'][0] + dk), E['k1'], amp, **q)}
KS = {'unif': 'in', 'rod': 'out', 'rod, test I': 'out'}
G = {}
for c, F in MC.items():
    if F is None: continue
    p0 = PK[c.split(',')[0]]; b = win(p0()); dk = win(p0(k[KS[c]][1])) / b - 1; db = win(p0(bs=1 + float(E['k1']['beta'][1] / E['k1']['beta'][0]))) / b - 1
    x, s = ms(win(F.sum(-1))); g = x / b - 1; se = np.sqrt((s / b)**2 + (x / b * dk)**2 + (x / b * db)**2); G[c] = (g, se, x, s)
    R['gap ' + c] = dict(n=len(F), windows=list(WN), mc=x.tolist(), mc_se=s.tolist(), pk=b.tolist(), gap=g.tolist(), se=se.tolist(), pk_change_per_k_se=dk.tolist())
    print(f'\n{c} n={len(F)}\n  OpenMC {np.round(x,3)} +- {np.round(s,3)}\n  PK     {np.round(b,3)}\n  gap %  {np.round(100*g,1)} +- {np.round(100*se,1)}  (k part {np.round(100*dk,1)})')
b = win(PK['rod']()); R['pk_sensitivity_pct'] = {n: (100 * (win(PK['rod'](**q)) / b - 1)).tolist() for n, q in {'rho +10 pcm': dict(dk=1e-4), 'beta +2 %': dict(bs=1.02), 'Lambda +2 %': dict(Ls=1.02)}.items()}; print('\nPK sensitivity %', {a: np.round(v, 1) for a, v in R['pk_sensitivity_pct'].items()})
# fission-matrix model
if fi['out']:
    pc = h5py.File(OLD + '/eig/ic/initial_condition.h5')['precursors'][:]; h = 7.5 * core.PITCH
    ix, iy = (((pc[a] + h) / core.PITCH).astype(int) for a in 'xy'); iz = ((pc['z'] - core.Z0) / (core.Z1 - core.Z0) * 8).astype(int).clip(0, 7)
    bank = np.bincount(iz * 225 + iy * 15 + ix, weights=pc['wgt'], minlength=1800)[fu]; bank /= bank.sum(); long_ = E['k0']['P'] / E['k0']['P'].sum()
    e = E['k1']; mk = lambda f, kt: FM(f, e['beta_i'], e['lam_i'], kt, float(e['Lambda'][0])); m = mk(fi['out'], k['out'][0])
    nub = sum(np.load(f)['nu'].sum() for f in fi['out']) / sum(np.load(f)['fis'].sum() for f in fi['out']); F0 = kd0 / nub; SUB = 100
    print('\nmatrix k', m.k, 'tally k', k['out'][0], 'beta matrix / IFP', m.beta_fm, e['beta_i'].sum()); imp = lambda s: float(m.adj @ s / (m.adj @ m.phi)); R['importance'] = dict(bank=imp(bank), long_run=imp(long_)); print('initial precursors, worth relative to rods-out source', R['importance'])
    f = {'actual starting file': m.run(t, kd0, bank, SUB) / F0, 'long static shape': m.run(t, kd0, long_, SUB) / F0, 'rods-out shape (no spatial effect)': m.run(t, kd0, m.phi, SUB) / F0}
    f1 = np.array([win(mk([q], k['out'][0]).run(t, kd0, bank, SUB).sum(1) / F0) for q in fi['out']]); fs = f1.std(0, ddof=1) / len(f1)**.5 if len(f1) > 1 else 0 * f1[0]
    fk = win(mk(fi['out'], k['out'][0] + k['out'][1]).run(t, kd0, bank, SUB).sum(1) / F0); w0 = win(f['actual starting file'].sum(1)); fe = np.hypot(fs, fk - w0)
    for n, a in f.items(): w = win(a.sum(1)); R['fm ' + n] = dict(power=w.tolist(), gap_to_pk=(w / b - 1).tolist(), lower_half=half(a).tolist()); print(f'FM {n:36s} power {np.round(w,3)}  gap to PK % {np.round(100*(w/b-1),1)}')
    R['fm_err'] = fe.tolist(); print('FM error', np.round(fe, 3))
    for c in ('rod', 'rod, test I'):
        if MC[c] is None: continue
        g, se, x, s = G[c]; d = x / w0 - 1; q = np.hypot(s, fe) / w0; z = d / q; R[f'OpenMC over FM, {c}'] = dict(rel=d.tolist(), se=q.tolist(), sigma=z.tolist()); print(f'OpenMC / FM - 1, {c}: % {np.round(100*d,1)} +- {np.round(100*q,1)}  sigma {np.round(z,2)}')
        W = np.moveaxis(win(MC[c], 1), -1, 1); a, s2 = ms(half(W)); fw = half(np.moveaxis(win(f['actual starting file'], 0), -1, 0)); R[f'tilt {c}'] = dict(mc=a.tolist(), se=s2.tolist(), fm=fw.tolist()); print(f'  lower-half share OpenMC {np.round(a,4)} +- {np.round(s2,4)}  FM {np.round(fw,4)}  static {half(E["k0"]["P"]):.4f} -> {half(E["k1"]["P"]):.4f}')
I = [list(WN).index(a) for a in ('A 0-20 ms', 'B 0-100 ms')]; V = {}
if 'unif' in G: V['a'] = bool((abs(G['unif'][0] / G['unif'][1])[I] < 2.5).all()); print('\nuniform gap / error (A, B)', np.round((G['unif'][0] / G['unif'][1])[I], 2))
if 'unif' in G and 'rod' in G: z = (G['rod'][0] - G['unif'][0]) / np.hypot(G['rod'][1], G['unif'][1]); V['b'] = bool((z[I] < -3).any()); print('rod - uniform, sigma (A, B)', np.round(z[I], 2)); R['rod_minus_unif_sigma'] = z.tolist()
if fi['out'] and 'rod' in G and not PILOT: V['c'] = bool((abs(np.array(R['OpenMC over FM, rod']['sigma']))[I] < 2.5).all())
R['verdict'] = V; print('verdict', V); json.dump(R, open(H + ('/pilot/results_pilot.json' if PILOT else '/results_J.json'), 'w'), indent=1)
