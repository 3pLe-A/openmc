"""C5G7-TD analysis: MC (replica-level errors) against point kinetics built from
static runs, and against curves read off Ryu et al., M&C 2017 (nTRACER, McCARD)."""
import glob, json, os, sys
import numpy as np, h5py
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.expandvars('$OPENMC_TD_ROOT/basic')]
import pk
from c5g7 import D
S = json.load(open(H + '/static_2d.json')); DIG = json.load(open(H + '/digitised.json')) if os.path.exists(H + '/digitised.json') else {}   # reference curves: not included, see README.md
k0, s0 = S['k0']['k']; F0 = S['ic']['F0_per_n']; T = np.arange(121) * .025; MID = (np.arange(40) + .5) / 40
rho = lambda n: k0 and (1 / k0 - 1 / S[n]['k'][0]) * k0          # dynamic reactivity 1 - k0/k
srho = lambda n: np.hypot(s0 / k0, S[n]['k'][1] / S[n]['k'][0])
beta = 1 - S['prompt']['k'][0] / k0; sbeta = np.hypot(s0, S['prompt']['k'][1]) / k0
Lam = (k0 / S['alpha']['k'][0] - 1) / 600.0; sLam = np.hypot(s0, S['alpha']['k'][1]) / k0 / 600
FR = np.array(S.get('fuel_fraction', [.55, .1, .2, .15]))        # fission share of the 4 fuels
bi = D['beta'] @ FR; bi = bi / bi.sum() * beta; li = (D['lam'] * D['beta']) @ FR / (D['beta'] @ FR)
def worth(kind, x):
    """interpolated reactivity: polynomial through zero and the three static points"""
    v = np.array([.01, .05, .10] if kind == 'rod' else [.05, .10, .20]); n = ['rod_0.01', 'rod_0.05', 'rod_0.1'] if kind == 'rod' else ['mod_0.95', 'mod_0.9', 'mod_0.8']
    c = np.linalg.solve(np.vander(v, 4)[:, :3], [rho(q) for q in n]); return np.polyval(np.append(c, 0), x)
def levels(c):
    z = np.zeros(40)
    if c == 'null': return 'rod', np.zeros(120)
    if c == 'TD0-1': return 'rod', np.r_[z + .1, z + .05, z]
    a = {'TD1-1': .01, 'TD2-1': .1, 'TD3-4': .2}[c] * MID; return ('mod' if c == 'TD3-4' else 'rod'), np.r_[a, a[::-1], z]
def pkc(c, b=1.0, drho=0.0):
    k, x = levels(c); r = worth(k, x) + drho; B = bi * b
    y0 = pk.equilibrium(bi * b, li, Lam); _, avg = pk.solve(T, lambda s: r[s], B, li, Lam, y0); return avg[:, 0], r
def mc(c):
    fs = sorted(glob.glob(f'{H}/prod2d/{c}/j*/dynamic.h5')); X = []; w = 0
    for f in fs:
        with h5py.File(f) as h:
            r = h['results'][()]; X.append(r[:, :, 7]); w += r[:, :, 12].sum()
    return np.concatenate(X) / F0, w
WIN = {'null': [(0, 1), (1, 2), (2, 3)], 'TD0-1': [(.1, 1), (1.1, 2), (2.1, 3)]}
def main(cases):
    out = dict(k0=[k0, s0], beta=[beta, sbeta], Lambda=[Lam, sLam]); print(out)
    for c in cases:
        F, w = mc(c); n = len(F); m, e = F.mean(0), F.std(0, ddof=1) / n**.5
        p, r = pkc(c); dk = (pkc(c, drho=s0 / k0)[0] - pkc(c, drho=-s0 / k0)[0]) / 2
        # value at 0.1 s marks: mean of the two adjacent steps
        tp = np.arange(1, 30) * .1; ii = np.round(tp / .025).astype(int); P2 = .5 * (F[:, ii - 1] + F[:, ii])
        mp, ep = P2.mean(0), P2.std(0, ddof=1) / n**.5
        q = dict(replicas=n, core_h=w / 3600, rho_dollar=[float(r[0] / beta), float(r[39] / beta), float(r[60] / beta)], t=(T[:-1] + .0125).tolist(), F=m.tolist(), err=e.tolist(), pk=p.tolist(), windows=[])
        for a, b in WIN.get(c, [(.2, 1), (1, 1.8), (2.1, 3)]):
            s = (T[:-1] >= a - 1e-9) & (T[1:] <= b + 1e-9); x = F[:, s].mean(1); g = p[s].mean()
            row = dict(t=[a, b], mc=x.mean(), err=x.std(ddof=1) / n**.5, err_k0=abs(dk[s].mean()), pk=g, mc_over_pk=x.mean() / g)
            if c in DIG:
                d = np.array(DIG[c]['nTRACER'])[1:30]; ok = (tp > a + .05) & (tp < b - .05) & np.isfinite(d)
                if c == 'TD3-4': ok &= abs(tp - 2.3) > .01
                y = P2[:, ok].mean(1); row.update(pts=int(ok.sum()), mc_pts=y.mean(), err_pts=y.std(ddof=1) / n**.5, nTRACER=float(d[ok].mean()), diff=y.mean() - float(d[ok].mean()))
                tl = np.array(DIG[c]['t_line']); L = [z if len(z) else [np.nan] for z in DIG[c]['McCARD_candidates']]
                jj = np.floor(tl / .025 + 1e-6).astype(int); ml = F[:, jj - 1:jj + 1] if 0 else .5 * (F[:, jj - 1] + F[:, jj])
                near = np.array([min(z, key=lambda v: abs(v - u)) if np.isfinite(z[0]) else np.nan for z, u in zip(L, np.interp(tl, np.r_[0, tp], np.r_[1, d]))]); ok2 = (tl > a + .04) & (tl < b) & np.isfinite(near)
                y = ml[:, ok2].mean(1); row.update(McCARD=float(near[ok2].mean()), diff_McCARD=y.mean() - float(near[ok2].mean()))
            q['windows'].append({k: (float(v) if not isinstance(v, (list, int)) else v) for k, v in row.items()}); print(c, n, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in q['windows'][-1].items()})
        out[c] = q
        fig, ax = plt.subplots(2, 1, figsize=(8, 7), sharex=True, height_ratios=[3, 1]); tt = T[:-1] + .0125
        ax[0].fill_between(tt, m - 2 * e, m + 2 * e, color='#2a78d6', alpha=.3, lw=0); ax[0].plot(tt, m, color='#2a78d6', label=f'OpenMC dynamic, {n} replicas (band 2σ)'); ax[0].plot(tt, p, '--', color='#52514e', label='point kinetics, static OpenMC data')
        if c in DIG: ax[0].plot(DIG[c]['t'], DIG[c]['nTRACER'], 'o', ms=4, mfc='none', color='#eb6834', label='nTRACER (read off figure)'); ax[1].plot(tp, mp - np.array(DIG[c]['nTRACER'])[1:30], 'o', ms=4, mfc='none', color='#eb6834')
        ax[1].plot(tt, m - p, color='#52514e'); ax[1].axhline(0, lw=.5, color='k'); ax[1].fill_between(tt, -2 * e, 2 * e, color='#2a78d6', alpha=.3, lw=0); ax[1].set_ylabel('MC - other'); ax[1].set_xlabel('time [s]'); ax[0].set_ylabel('fission rate / initial'); ax[0].set_title(c); ax[0].legend()
        fig.tight_layout(); fig.savefig(f'{H}/H_{c}.png', dpi=150); plt.close(fig)
    json.dump(out, open(H + '/results_H.json', 'w'), indent=1)
if __name__ == '__main__': main(sys.argv[1:] or [c for c in ('null', 'TD0-1', 'TD1-1', 'TD2-1', 'TD3-4') if glob.glob(f'{H}/prod2d/{c}/j*/dynamic.h5')])
