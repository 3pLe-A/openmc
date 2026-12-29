"""Diagnostics made AFTER the results were seen (not acceptance criteria)."""
import io, contextlib, json, numpy as np
with contextlib.redirect_stdout(io.StringIO()): exec(open('analyze_i.py').read())
import pk
o = {}
# a) Doppler weights in the reference: power^2 (first order) against power
def run_w(weight, mode='space', shape=None, Tgiven=None):
    P1 = E['k1']['P']; ps = P1 / P1.sum(); w = {'p2': ps**2 / np_, 'p1': ps, 'p2_sym': (E['k0']['P'] / E['k0']['P'].sum())**2 / np_}[weight]; w = w / w.sum()
    a = (kv[0]/kv[1] - kv[0]/kv[2]) / (w * (np.sqrt(T0+100) - np.sqrt(T0))).sum(); C.reset(q0); s0 = C.fuel_avg(); q1 = ps * (q0*np_).sum() / np_
    y = pk.equilibrium(E['k1']['beta_i'], E['k1']['lam_i'], float(E['k1']['Lambda'][0])); F = []; Rr = []
    for i, h in enumerate(dt):
        f = 0
        for _ in range(5):
            T = T0 + C.fuel_avg() - s0 if Tgiven is None else (T0 if i == 0 else Tgiven[i-1])
            r = 1 - kv[0]/kv[1] + a * (w * (np.sqrt(T) - np.sqrt(T0))).sum()
            e, av = pk.solve([0, h/5], lambda s: r, E['k1']['beta_i'], E['k1']['lam_i'], float(E['k1']['Lambda'][0]), y); y = e[0]; f += av[0,0]/5
            C.advance(h/5, q1 * av[0,0] * amp, nsub=1)
        F.append(f * amp); Rr.append(r)
    return win(np.array(F)), 1e5 * Rr[-1]
amp = float(E['k1']['F0'] / E['k0']['F0'])
o['MC'] = MC['space'][0].tolist()
for w_ in ('p2', 'p1', 'p2_sym'): a, b = run_w(w_); o['pk_weight_' + w_] = a.tolist() + [b]
Tm = T0 + rise.mean(0); a, b = run_w('p2', Tgiven=Tm); o['pk_with_MC_mean_T_p2'] = a.tolist() + [b]
# b) power shape: share of the 200 regions whose share grows most on withdrawal
s0 = E['k0']['P']/E['k0']['P'].sum(); s1 = E['k1']['P']/E['k1']['P'].sum(); g = np.argsort(s1 - s0)[-200:]
o['share200_static_before_after'] = [float(s0[g].sum()), float(s1[g].sum())]
for k in ('null', 'off', 'space', 'mean'):
    Fk = D[k]['F']; x = win(Fk[..., g].sum(-1)) / win(Fk.sum(-1)); o['share200_' + k] = [x.mean(0).tolist(), (x.std(0, ddof=1)/len(x)**.5).tolist()]
# c) COMSOL against replay, core total stored heat in the fuel (change from step 1)
A = B = 0
for F, Tc in zip(D['space']['F'], D['space']['Tf']):
    Ts = replay(F)[0]; A += ((Tc[-1]-Tc[0]) * np_).sum(); B += ((Ts[-1]-Ts[0]) * np_).sum()
o['comsol_over_fd_fuel_heat_step1_to_end'] = float(A/B)
# d) significance as Student t
from scipy import stats
o['p_values_t17_space_vs_pk'] = [float(2*stats.t.sf(abs(x), 17)) for x in R['4_space_vs_pk']['sigma']]
o['window_correlation_2_3'] = float(np.corrcoef(MC['space'][3].T)[1,2])
o['by_seed'] = {s: win(np.load(f'tr/space_comsol_s{s}/regions.npz')['driver']/F0).mean(0).tolist() for s in (201,202,203)}
o['pk_space_over_mean'] = (PK['space'][0]/PK['mean'][0]).tolist()
json.dump(o, open('diag_I.json','w'), indent=1); print(json.dumps(o, indent=1))
