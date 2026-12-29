import io, contextlib, json, numpy as np
with contextlib.redirect_stdout(io.StringIO()): exec(open('analyze_i.py').read())
kT, sT = [float(v) for v in np.load('eig/k1_Tfinal/result.npz')['k']]; Tf = np.load('T_final_mean.npy'); o = {}
rod = 1 - kv[0]/kv[1]; st = kv[0]/kv[1] - kv[0]/kT
ps = E['k1']['P']/E['k1']['P'].sum(); PT = np.load('eig/k1_Tfinal/result.npz')['P']; pT = PT/PT.sum(); g = np.argsort(ps - E['k0']['P']/E['k0']['P'].sum())[-200:]
for nm, w in dict(power_squared=ps**2/np_, power=ps, geometric_k1_kT=ps*pT/np_).items():
    w = w/w.sum(); s = (w*(np.sqrt(Tf)-np.sqrt(T0))).sum()/(w*(np.sqrt(T0+100)-np.sqrt(T0))).sum(); d = s*(kv[0]/kv[1]-kv[0]/kv[2])
    e = np.sqrt((kv[0]/kT**2*sT)**2 + ((1-s)*kv[0]/kv[1]**2*float(K[1][1]))**2 + (s*kv[0]/kv[2]**2*float(K[2][1]))**2)
    o[nm] = dict(point_total_pcm=1e5*(rod+d), static_total_pcm=1e5*(1-kv[0]/kT), doppler_point=-1e5*d, doppler_static=-1e5*st, diff_pcm=1e5*(d-st), err_pcm=1e5*e, sigma=(d-st)/e)
o['share200'] = dict(k1=float(ps[g].sum()), k1_Tfinal=float(pT[g].sum()))
# post-hoc: same point kinetics, Doppler scaled to the static result
sc = o['power_squared']['doppler_static']/o['power_squared']['doppler_point']; w = ps**2/np_; w /= w.sum()
a1 = (kv[0]/kv[1]-kv[0]/kv[2])/(w*(np.sqrt(T0+100)-np.sqrt(T0))).sum()
for m in ('space',):
    f = pkfc.run(t, rod, a1*sc, E['k1']['beta_i'], E['k1']['lam_i'], float(E['k1']['Lambda'][0]), q0, E['k1']['P'], np_, T0, m, amp=float(E['k1']['F0']/E['k0']['F0']), sub=5)
    o['scale'] = sc; o['pk_scaled_windows'] = win(f[0]).tolist(); o['MC'] = MC[m][0].tolist(); o['MC_se'] = MC[m][1].tolist(); o['pk_se'] = PK[m][1].tolist()
R['5_balance'] = o; json.dump(R, open('results_I.json','w'), indent=1); print(json.dumps(o, indent=1))
