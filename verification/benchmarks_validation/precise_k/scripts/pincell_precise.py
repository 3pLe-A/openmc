"""Step 3: CE pin-cell +/-50 ppm boron transients (verification V4) with
nu divided by the precise k0 (Settings.dynamic['keff']), compared with
point kinetics using rho_dyn = 1 - k0/k1 from the precise k0 and k1.
Same transient settings as V4 (N = M = 1e4, 10 replicas, 0-30 ms, same
IC file, IFP beta_i, lambda_i and Lambda_dyn = num_t/den from the V4
eigen_ic run). Output: precise_k/pincell/ and
precise_k/pincell_precise_summary.json, pincell_precise.png."""
import json
import os
import subprocess
import sys
import time

import numpy as np
import openmc
import openmc.lib

import pk_common as P

V4 = P.V4
sys.path.insert(0, P.VER)
import pk  # noqa: E402,F811

K = json.load(open(os.path.join(P.WORK, 'precise_k_summary.json')))
VD = os.path.join(P.VER, 'v4_ce_pincell')
IC = os.path.join(VD, 'eigen_ic', 'initial_condition.h5')
OUT = os.path.join(P.WORK, 'pincell')
os.makedirs(OUT, exist_ok=True)
s_old = json.load(open(os.path.join(VD, 'summary.json')))
rep_old = json.load(open(os.path.join(P.VER, 'results', 'verification_report.json')))['v4_ce_pincell']

sp = openmc.StatePoint(os.path.join(VD, 'eigen_ic', 'statepoint.150.h5'))
tif = sp.get_tally(name='ifp')
num_t = tif.get_values(scores=['ifp-time-numerator']).ravel()[0]
den = tif.get_values(scores=['ifp-denominator']).ravel()[0]
sd_t = tif.get_values(scores=['ifp-time-numerator'], value='std_dev').ravel()[0]
sd_d = tif.get_values(scores=['ifp-denominator'], value='std_dev').ravel()[0]
ell = num_t / den
sell = ell * np.hypot(sd_t / num_t, sd_d / den)
beta_i = np.array(s_old['beta_i'])
lam_i = np.array(s_old['lambda_i'])
beta = beta_i.sum()

k0 = K['pin_1000ppm']['k_final']
K1 = {'minus50ppm': K['pin_950ppm']['k_final'],
      'plus50ppm': K['pin_1050ppm']['k_final']}

summary = {'k0_precise': k0, 'k0_previous': s_old['k0'], 'Lambda_dyn': ell,
           'Lambda_dyn_std': sell, 'beta_eff': beta, 'cases': {}}
fn = os.path.join(P.WORK, 'pincell_precise_summary.json')
for case in ('minus50ppm', 'plus50ppm'):
    d = os.path.join(OUT, f'transient_{case}')
    os.makedirs(d, exist_ok=True)
    h5 = os.path.join(d, 'dynamic.h5')
    wall = None
    if not os.path.exists(h5):
        m = V4.build_model('fixed source', ic=IC)
        dyn = dict(m.settings.dynamic)
        dyn['keff'] = k0[0]
        m.settings.dynamic = dyn
        m.export_to_model_xml(os.path.join(d, 'model.xml'))
        t0 = time.time()
        subprocess.run([sys.executable, V4.__file__, str(V4.REPLICAS),
                        str(V4.N), str(V4.T_END), '--transient', case],
                       cwd=d, check=True,
                       stdout=open(os.path.join(d, 'out.txt'), 'w'),
                       stderr=subprocess.STDOUT)
        wall = time.time() - t0
        json.dump({'wall_s': wall}, open(os.path.join(d, 'wall.json'), 'w'))
    else:
        wall = json.load(open(os.path.join(d, 'wall.json')))['wall_s']
    res = openmc.lib.DynamicResults.from_hdf5(h5)
    k1 = K1[case]
    rho = 1.0 - k0[0] / k1[0]
    srho = np.hypot(k0[1] / k1[0], k0[0] * k1[1] / k1[0] ** 2)
    times = np.concatenate([[0.0], np.asarray(res.times)])
    tm = np.asarray(res.midpoints)
    pkr = {}
    for lab, rr, LL in [('', rho, ell), ('lo', rho - srho, ell),
                        ('hi', rho + srho, ell), ('Llo', rho, ell - sell),
                        ('Lhi', rho, ell + sell)]:
        _, ya = pk.solve(times, lambda s_: rr, beta_i, lam_i, LL)
        pkr[lab] = ya[:, 0]
    lo = np.minimum.reduce(list(pkr.values()))
    hi = np.maximum.reduce(list(pkr.values()))
    mc, sd = res.mean_std('neutron_density')
    z = (mc - pkr['']) / sd
    zc = (mc - pkr['']) / np.hypot(sd, 0.5 * (hi - lo))
    late = tm > 0.5 * tm[-1]
    st = {'rms_z': float(np.sqrt(np.mean(z ** 2))), 'mean_z': float(z.mean()),
          'max_abs_z': float(np.abs(z).max()),
          'frac_within_2sigma': float(np.mean(np.abs(z) < 2)),
          'max_rel_err': float(np.max(np.abs(mc / pkr[''] - 1))),
          'rms_z_incl_pk_uncertainty': float(np.sqrt(np.mean(zc ** 2))),
          'plateau_mc': float(np.average(mc[late], weights=1 / sd[late] ** 2)),
          'plateau_pk': float(pkr[''][late].mean())}
    st['plateau_mc_std'] = float(1 / np.sqrt(np.sum(1 / sd[late] ** 2)))
    summary['cases'][case] = dict(
        k1_precise=k1, k1_previous=s_old['cases'][case]['k1'],
        rho_dyn=rho, rho_dyn_std=srho, rho_dyn_over_beta=rho / beta,
        rho_dyn_previous=rep_old['cases'][case]['rho_dyn'],
        rho_dyn_std_previous=rep_old['cases'][case]['rho_dyn_std'],
        stats=st, stats_previous=rep_old['cases'][case]['stats'],
        wall_s=wall, t_mid=tm.tolist(), n_avg_mc=mc.tolist(),
        n_avg_std=sd.tolist(), pk=pkr[''].tolist(), pk_lo=lo.tolist(),
        pk_hi=hi.tolist(), z=z.tolist(),
        n_avg_mc_previous=s_old['cases'][case]['n_avg_mc'],
        n_avg_std_previous=s_old['cases'][case]['n_avg_std'])
    print(case, f'rho {rho*1e5:.1f} +- {srho*1e5:.1f} pcm = {rho/beta:+.4f} beta;',
          {k: round(v, 3) for k, v in st.items()}, flush=True)
    json.dump(summary, open(fn, 'w'), indent=1)

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
fig, axes = plt.subplots(2, 2, figsize=(13, 7), sharex=True)
for j, (case, c) in enumerate(summary['cases'].items()):
    t = np.array(c['t_mid']) * 1e3
    p = np.array(c['pk'])
    ax = axes[0, j]
    ax.fill_between(t, c['pk_lo'], c['pk_hi'], color='0.8',
                    label='PK, ±1σ in ρ and Λ')
    ax.plot(t, p, 'k-', label='point kinetics (precise k0, k1)')
    ax.errorbar(t, c['n_avg_mc'], yerr=2 * np.array(c['n_avg_std']), fmt='o',
                ms=3, label='dynamic MC, ν/k0 precise, ±2σ')
    ax.set_title(f"CE pin cell {case}: ρ_dyn = {c['rho_dyn_over_beta']:+.4f} β_eff "
                 f"(±{c['rho_dyn_std']/summary['beta_eff']:.4f})")
    ax.set_ylabel('n(t)/n(0), step average')
    ax.legend(fontsize=8)
    ax = axes[1, j]
    ax.fill_between(t, (np.array(c['pk_lo']) / p - 1) * 100,
                    (np.array(c['pk_hi']) / p - 1) * 100, color='0.8')
    ax.errorbar(t, (np.array(c['n_avg_mc']) / p - 1) * 100,
                yerr=200 * np.array(c['n_avg_std']) / p, fmt='o', ms=3,
                label='this run')
    ax.axhline(0, color='k', lw=0.8)
    ax.set_xlabel('time [ms]')
    ax.set_ylabel('MC/PK − 1 [%]')
    ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(P.WORK, 'pincell_precise.png'), dpi=130)
