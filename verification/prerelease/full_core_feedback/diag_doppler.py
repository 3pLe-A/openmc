"""Why 289 (point model) against 228 pcm (static)? Weighting, linearity, temperature range."""
import json, os, sys, numpy as np, core
H = os.path.dirname(os.path.abspath(__file__))
E = {n: dict(np.load(f'{H}/eig/{n}/result.npz')) for n in ('k0', 'k1', 'k1_p100', 'k1_Tfinal')}; T0 = np.load(H + '/T0.npy'); Tf = np.load(H + '/T_final_mean.npy'); n = E['k0']['npins']
k0, k1, kp = [float(E[x]['k'][0]) for x in ('k0', 'k1', 'k1_p100')]; ps = E['k1']['P']/E['k1']['P'].sum(); g = np.argsort(ps - E['k0']['P']/E['k0']['P'].sum())[-200:]
hot = T0.copy(); hot[g] += 100
F = {'k1_p200': T0 + 200, 'k1_hot200_p100': hot, 'k1_half_rise': T0 + .5*(Tf - T0)}
pred = {}
for nm, T in dict(F, k1_Tfinal=Tf).items():
    for wn, w in (('p2', ps**2/n), ('p1', ps)):
        w = w/w.sum(); f = lambda t: (w*(np.sqrt(t)-np.sqrt(T0))).sum()/(w*(np.sqrt(T0+100)-np.sqrt(T0))).sum(); lin = (w*(T-T0)).sum()/100
        pred[f'{nm}_{wn}'] = dict(sqrtT=round(1e5*f(T)*(k0/k1-k0/kp), 1), linear=round(1e5*lin*(k0/k1-k0/kp), 1))
if sys.argv[1:] == ['pred']:
    print(json.dumps(pred, indent=1)); print('T0 range', T0.min(), T0.max(), 'Tf max', Tf.max()); sys.exit()
from fc_prod import go
o = {'pred': pred}
for nm, b, sd in (('k1_p200', 440, 31), ('k1_hot200_p100', 840, 32), ('k1_half_rise', 840, 33)):
    r = go(nm, F[nm], (core.Z0, core.Z1), particles=200000, batches=b, inactive=40, src=H + '/eig/k1/statepoint.1240.h5', seed=sd)
    k, s = map(float, r['k']); o[nm] = dict(k=[k, s], doppler_pcm=1e5*(k0/k1-k0/k), err=1e5*np.hypot(s, E['k1']['k'][1])); json.dump(o, open(H + '/diag_doppler.json', 'w'), indent=1); print(nm, o[nm], flush=True)
