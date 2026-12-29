# Doppler: which weighting predicts the static runs, with settled references
import json, numpy as np
Z = lambda n: np.load(f'eig/{n}/result.npz'); K = lambda n: np.array(Z(n)['k'], float); T0 = np.load('T0.npy'); Tf = np.load('T_final_mean.npy'); k0 = K('k0')[0]; np_ = Z('k0')['npins']
P1 = Z('k1b')['P'] if 'P' in Z('k1b') else Z('k1')['P']; ps = P1/P1.sum(); pp = Z('k1')['P']/Z('k1')['P'].sum(); g = np.argsort(pp - Z('k0')['P']/Z('k0')['P'].sum())[-200:]; hot = T0.copy(); hot[g] += 100
D = lambda n, r: (1e5*(k0/K(r)[0] - k0/K(n)[0]), 1e5*np.hypot(K(n)[1], K(r)[1])); o = {}
F = dict(k1_Tfinal=Tf, k1_half_rise=T0+.5*(Tf-T0), k1_hot200_p100=hot)
for ref, cal, dT in (('k1','k1_p100',100), ('k1b','k1b_p100',100), ('k1b','k1_p200',200)):
    c = D(cal, ref); print('reference', ref, 'strength from', cal, np.round(c, 1))
    for wn, w in (('p2', ps**2/np_), ('p1', ps)):
        w = w/w.sum(); h = lambda t: (w*(np.sqrt(t) - np.sqrt(T0))).sum()
        for n, t in F.items():
            x = h(t)/h(T0 + dT); m = D(n, ref); d = x*c[0]; e = np.hypot(x*c[1], m[1]); o[f'{ref}|{cal}|{wn}|{n}'] = dict(point=d, static=m[0], err=e, z=(d-m[0])/e); print(f'   {wn} {n:15s} point {d:7.1f} static {m[0]:7.1f} +- {m[1]:.1f}  z {(d-m[0])/e:5.1f}')
print('rho static final: k1b-based worth', 1e5*(1-k0/K('k1b')[0]), 'old', 1e5*(1-k0/K('k1')[0]), 'Tfinal', 1e5*(1-k0/K('k1_Tfinal')[0]))
json.dump(o, open('results_dop2.json', 'w'), indent=1)
