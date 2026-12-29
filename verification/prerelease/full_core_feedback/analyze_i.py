"""Analysis of test I (BEAVRS full-core feedback) against ACCEPTANCE_I.md.
All Monte Carlo errors are the spread between replicas of window means."""
import glob, json, os, sys
import numpy as np
os.environ.setdefault('OMP_NUM_THREADS', '2')
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import pkfc, channels_fd as cf
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

E = {n: dict(np.load(f'{H}/eig/{n}/result.npz')) for n in ('k0', 'k1', 'k1_p100')}
c = json.load(open(f'{H}/tr/space_comsol_s201/cfg.json')); q0 = np.array(c['q0']); T0 = np.array(c['T0']); t = np.array(c['times']); dt = np.diff(t)
np_ = E['k0']['npins']; dz = 365.76e-2 / 8; F0 = c['F0']
import core; dz = (core.Z1 - core.Z0) / 8 * 1e-2
W = [(0, .1), (.1, .2), (.2, .3)]
win = lambda F: np.stack([(F[..., (t[:-1] >= a - 1e-9) & (t[1:] <= b + 1e-9)] * dt[(t[:-1] >= a - 1e-9) & (t[1:] <= b + 1e-9)]).sum(-1) / (b - a) for a, b in W], -1)
R = {}
def load(case):
    d = [np.load(f) for f in sorted(glob.glob(f'{H}/tr/{case}_*_s???/regions.npz'))]
    fu = d[0]['fuelled']
    return dict(F=np.concatenate([x['F'][..., fu] for x in d]) / F0, Tf=np.concatenate([x['T'] for x in d]), drv=np.concatenate([x['driver'] for x in d]) / F0, full=np.concatenate([x['F'].sum(-1) for x in d]) / F0)
D = {k: load(k) for k in ('null', 'space', 'mean', 'off')}

# 1 region sums
R['1_region_sum_max'] = max(float(abs(d['full'] / d['drv'] - 1).max()) for d in D.values())
MC = {}
for k, d in D.items():
    w = win(d['drv']); n = len(w); MC[k] = (w.mean(0), w.std(0, ddof=1) / n**.5, n, w)

# references. rho = 1 - k0/k (transient nu is divided by k0)
def ref(mode, k0, k1, kp, beta_scale=1.0):
    p = E['k1']['P']; ps = p / p.sum(); w = ps**2 / np_; w /= w.sum()
    a1 = (k0 / k1 - k0 / kp) / (w * (np.sqrt(T0 + 100) - np.sqrt(T0))).sum()
    return pkfc.run(t, 1 - k0 / k1, a1, E['k1']['beta_i'] * beta_scale, E['k1']['lam_i'], float(E['k1']['Lambda'][0]), q0, p, np_, T0, mode, amp=float(E['k1']['F0'] / E['k0']['F0']), sub=5, lagged=False)
K = [E[n]['k'] for n in ('k0', 'k1', 'k1_p100')]; kv = [float(x[0]) for x in K]; PK = {}
for m in ('off', 'space', 'mean'):
    b = ref(m, *kv); wb = win(b[0]); v = 0
    for i in range(3):
        kk = list(kv); kk[i] += float(K[i][1]); v = v + (win(ref(m, *kk)[0]) - wb)**2
    v = v + (win(ref(m, *kv, beta_scale=1 + float(E['k1']['beta'][1] / E['k1']['beta'][0]))[0]) - wb)**2
    PK[m] = (wb, v**.5, b)
    np.savez(f'{H}/pk_{m}.npz', F=b[0], rho=b[1], T=b[2])
R['rod_worth_pcm'] = [1e5 * (1 - kv[0] / kv[1]), 1e5 * float(np.hypot(K[0][1], K[1][1]))]
R['rod_worth_dollar'] = R['rod_worth_pcm'][0] * 1e-5 / float(E['k1']['beta'][0])
R['windows'] = {k: dict(mean=MC[k][0].tolist(), se=MC[k][1].tolist(), n=MC[k][2]) for k in MC}
R['pk'] = {k: dict(mean=PK[k][0].tolist(), se=PK[k][1].tolist()) for k in PK}
R['2_null'] = dict(sigma=((MC['null'][0] - 1) / MC['null'][1]).tolist(), ok=bool((abs(MC['null'][0] - 1) < 3 * MC['null'][1]).all()))
def cmp(k):
    d = MC[k][0] - PK[k][0]; s = np.hypot(MC[k][1], PK[k][1])
    return dict(rel=(d / PK[k][0]).tolist(), sigma=(d / s).tolist(), rel_se=(s / PK[k][0]).tolist(), ok=bool(((abs(d) < 3 * s) | (abs(d) < .1 * PK[k][0]))[1:].all()))
R['3_off_vs_pk'] = cmp('off'); R['4_space_vs_pk'] = cmp('space'); R['mean_vs_pk_reported'] = cmp('mean')
d = MC['off'][0] - MC['space'][0]; s = np.hypot(MC['off'][1], MC['space'][1]); R['4_off_minus_space'] = dict(sigma=(d / s).tolist(), ok=bool((d > 3 * s)[1:].all()))
r = MC['space'][0] / MC['mean'][0]; R['7_space_over_mean'] = dict(ratio=r.tolist(), se=(r * np.hypot(MC['space'][1] / MC['space'][0], MC['mean'][1] / MC['mean'][0])).tolist())

# 5 (static k with the final mean temperature field)
dT = D['space']['Tf'] - cf.analytic_fuel_avg(q0); base = np.load  # steady offset: see below
C = cf.Channels(nf=20, ng=1, nc=4); C.reset(q0); Tss_fd = C.fuel_avg()
# COMSOL steady value: from the null-case server reply is not stored, so use set-point rule T = T0 + (T_th - T_th(0)); T_th(0) from verification offset
np.save(f'{H}/space_Tth_final_mean.npy', D['space']['Tf'][:, -1].mean(0))

# 6 thermal replay of recorded powers with the finite-volume model + balance
def replay(F):
    C.reset(q0); H0 = C.heat()[0].copy(); prod = cool = 0; Ts = []; w = np_ * dz
    for i, h in enumerate(dt):
        q = F[i] * c['qtot'] / (np_ * dz)
        for _ in range(10):
            C.advance(h / 10, q, nsub=1); prod += (q * w).sum() * h / 10; cool += (C.heat()[1] * w).sum() * h / 10
        Ts.append(C.fuel_avg().copy())
    st = ((C.heat()[0] - H0) * w).sum(); return np.array(Ts), prod, st, cool
bal = []; dd = []
for F, Tc in zip(D['space']['F'], D['space']['Tf']):
    Ts, p_, st, co = replay(F); bal.append((st + co) / p_ - 1); x = (Tc - Tc.mean()) * 0 + Tc - Ts; dd.append((x - x[0]))
R['6_energy_balance_fd_replay'] = float(np.abs(bal).max()); R['6_comsol_minus_fd_replay_change_after_step1_max_K'] = float(np.abs(dd).max())
off = np.mean([Tc[0] - replay(F[:1].repeat(32, 0))[0][0] for F, Tc in zip(D['space']['F'][:3], D['space']['Tf'][:3])], 0)
R['comsol_fd_offset_step1_K'] = [float(off.min()), float(off.mean()), float(off.max())]

# noise
wt = q0 * np_; wt = wt / wt.sum(); rise = D['space']['Tf'] - Tss_fd - off; m = (rise * wt).sum(-1)
R['rise_core_avg_K'] = {f'{t[i+1]:.2f}': [float(m[:, i].mean()), float(m[:, i].std(ddof=1))] for i in (11, 21, 31)}
R['rise_pk_K'] = {f'{t[i+1]:.2f}': float(((PK['space'][2][2][i] - Tss_fd) * wt).sum()) for i in (11, 21, 31)}
hot = np.argsort(rise[:, -1].mean(0))[-50:]; R['rise_hot50_K'] = [float(rise[:, -1][:, hot].mean()), float(rise[:, -1][:, hot].std(0, ddof=1).mean())]
sh = D['space']['F'] / D['space']['F'].sum(-1, keepdims=True); top = np.argsort(E['k1']['P'])[-200:]
R['share_noise_step_top200'] = float((sh[..., top].std(0, ddof=1) / sh[..., top].mean(0)).mean())
R['core_window_spread_per_replica'] = {k: (MC[k][3].std(0, ddof=1) / MC[k][0]).tolist() for k in MC}
Tf = T0 + rise[:, -1].mean(0); np.save(f'{H}/T_final_mean.npy', Tf); R['T_final_max_K'] = float(Tf.max())
R['5_rho_point_model_with_MC_T_pcm'] = None
p = E['k1']['P'] / E['k1']['P'].sum(); w = p**2 / np_; w /= w.sum(); a1 = (kv[0] / kv[1] - kv[0] / kv[2]) / (w * (np.sqrt(T0 + 100) - np.sqrt(T0))).sum()
R['5_rho_point_model_with_MC_T_pcm'] = float(1e5 * (1 - kv[0] / kv[1] + a1 * (w * (np.sqrt(Tf) - np.sqrt(T0))).sum())); R['5_rho_pk_end_pcm'] = float(1e5 * PK['space'][2][1][-1])
json.dump(R, open(f'{H}/results_I.json', 'w'), indent=1); print(json.dumps(R, indent=1))

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2)); tm = .5 * (t[1:] + t[:-1])
for k, col in zip(('off', 'space', 'mean', 'null'), ('C3', 'C0', 'C2', '0.5')):
    f = D[k]['drv']; ax[0].errorbar(tm, f.mean(0), f.std(0, ddof=1) / len(f)**.5, fmt='.', color=col, label={'off': 'no feedback', 'space': 'regional (COMSOL)', 'mean': 'core-average T', 'null': 'null'}[k])
    if k in PK: ax[0].plot(tm, PK[k][2][0], color=col)
ax[0].set(xlabel='time [s]', ylabel='power / initial', yscale='log', title='points: OpenMC, lines: point kinetics'); ax[0].legend()
ax[1].errorbar(t[1:], m.mean(0), m.std(0, ddof=1) / len(m)**.5, fmt='.', label='OpenMC + COMSOL'); ax[1].plot(t[1:], ((PK['space'][2][2] - Tss_fd) * wt).sum(-1), label='point kinetics + pins')
ax[1].set(xlabel='time [s]', ylabel='core-average fuel temperature rise [K]'); ax[1].legend(); fig.tight_layout(); fig.savefig(f'{H}/I_power.png', dpi=130)
