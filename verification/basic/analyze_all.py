"""Post-processing of all verification runs (no transport is re-run).

Corrections with respect to the first-pass analysis inside the run scripts:

* AZURV1: the plane source is spread over the y-z cross section A, so the
  flux per unit-area source is tally/(dx*dt) (the first pass also divided by
  A, giving a factor-4 error in the reference comparison only).
* Point kinetics for k0 != 1: during the transient the fission yields are
  divided by k0 (stationary initial state), so the reactivity felt by the
  transient after a perturbation that changes k0 -> k1 is
        rho_dyn = 1 - k0/k1        (not the static 1/k0 - 1/k1),
  and the generation time of the k0-normalized system is
        Lambda_dyn = k0 * Lambda_IFP   (IFP: Lambda = l/k).
  For the 1/v-absorber estimate, Lambda_dyn = (k0/k_alpha - 1)/alpha.
  beta_eff is unaffected.
"""
import json
import os
import sys

import numpy as np

import openmc
import openmc.lib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pk  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

OUT = os.path.join(HERE, 'results')
os.makedirs(OUT, exist_ok=True)
report = {}


def zstats(mc, sd, ref):
    z = (np.asarray(mc) - np.asarray(ref)) / np.asarray(sd)
    return {'rms_z': float(np.sqrt(np.mean(z ** 2))),
            'mean_z': float(np.mean(z)), 'max_abs_z': float(np.max(np.abs(z))),
            'frac_within_2sigma': float(np.mean(np.abs(z) < 2)),
            'max_rel_err': float(np.max(np.abs(np.asarray(mc) /
                                               np.asarray(ref) - 1)))}


# ---------------------------------------------------------------- V1
for ndg in (1, 6):
    d = os.path.join(HERE, f'v1_mg_infinite_dg{ndg}')
    s = json.load(open(os.path.join(d, 'summary.json')))
    rep = {'ic_C_over_n': s['ic_C_over_n'],
           'ic_C_over_n_exact': s['ic_C_over_n_exact'],
           'ic_Cg_over_n': s['ic_Cg_over_n'],
           'ic_Cg_over_n_exact': s['ic_Cg_over_n_exact'], 'cases': {}}
    fig, axes = plt.subplots(2, 3, figsize=(15, 7), sharex=True)
    for j, (case, r) in enumerate(s['cases'].items()):
        st = zstats(r['n_avg_mc'], r['n_avg_std'], r['n_avg_exact'])
        st_end = zstats(r['n_end_mc'], r['n_end_std'], r['n_end_exact'])
        st_c = zstats(r['C_mc'], r['C_std'], r['C_exact'])
        rep['cases'][case] = {'rho_over_beta': r['rho_over_beta'],
                              'n_step_avg': st, 'n_census': st_end,
                              'precursors': st_c, 'wall_s': r['wall_s'],
                              'particles_per_s': r['particles_per_s']}
        t = np.array(r['times'])
        ax = axes[0, j]
        ax.plot(t, r['n_avg_exact'], 'k-', label='exact PK, n (step avg)')
        ax.errorbar(t, r['n_avg_mc'], yerr=2 * np.array(r['n_avg_std']),
                    fmt='o', ms=3, label='dynamic MC ±2σ')
        ax.plot(t, r['C_exact'], 'k--', label='exact C/C0')
        ax.errorbar(t, r['C_mc'], yerr=2 * np.array(r['C_std']), fmt='s',
                    ms=3, mfc='none', label='MC C/C0')
        if r['rho_over_beta'] > 1:
            ax.set_yscale('log')
        ax.set_title(f"ρ = {r['rho_over_beta']:+.1f}β, {ndg} delayed group(s)"
                     f"  (rms z = {st['rms_z']:.2f})")
        ax.legend(fontsize=7)
        ax = axes[1, j]
        rel = np.array(r['n_avg_mc']) / np.array(r['n_avg_exact']) - 1
        ax.errorbar(t, rel * 100, yerr=200 * np.array(r['n_avg_std']) /
                    np.array(r['n_avg_exact']), fmt='o', ms=3)
        ax.axhline(0, color='k', lw=0.8)
        ax.set_xlabel('time [s]')
        ax.set_ylabel('MC/exact − 1 [%] (±2σ)')
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f'v1_mg_infinite_dg{ndg}.png'), dpi=130)
    plt.close(fig)
    report[f'v1_mg_infinite_dg{ndg}'] = rep

# ---------------------------------------------------------------- V2
d = os.path.join(HERE, 'v2_azurv1_c1.1')
s = json.load(open(os.path.join(d, 'summary.json')))
AREA = 4.0
rep = {'c': s['c'], 'N': s['N'], 'replicas': s['replicas'],
       'wall_s': s['wall_s'], 'particles_per_s': s['particles_per_s'],
       'times': {}}
fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
for t, r in s['times'].items():
    x = np.array(r['x'])
    mc = np.array(r['mc']) * AREA
    sd = np.array(r['std']) * AREA
    ex = np.array(r['exact'])
    tt = float(t)
    sel = (np.abs(x) < tt - 0.2) & (sd > 0)
    st = zstats(mc[sel], sd[sel], ex[sel])
    st['int_phi_mc'] = r['total_mc'] * AREA
    st['int_phi_exact'] = r['total_exact']
    rep['times'][t] = st
    axes[0].plot(x, ex, 'k-', lw=1)
    axes[0].errorbar(x, mc, yerr=2 * sd, fmt='.', ms=3,
                     label=f't = {t} s (rms z {st["rms_z"]:.2f})')
    ok = ex > 0
    axes[1].errorbar(x[ok], (mc[ok] / ex[ok] - 1) * 100,
                     yerr=200 * sd[ok] / ex[ok], fmt='.', ms=3,
                     label=f't = {t} s')
axes[0].set_xlabel('x [cm]')
axes[0].set_ylabel('φ(x,t) per unit-area source')
axes[0].set_title('AZURV1 (c = 1.1): dynamic MC ±2σ vs analytic (lines)')
axes[0].legend(fontsize=8)
axes[1].axhline(0, color='k', lw=0.8)
axes[1].set_ylim(-6, 6)
axes[1].set_xlabel('x [cm]')
axes[1].set_ylabel('MC/analytic − 1 [%]')
axes[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(OUT, 'v2_azurv1.png'), dpi=130)
plt.close(fig)
report['v2_azurv1'] = rep


# ---------------------------------------------------------------- V3, V4
def pk_compare(name, s, beta_i, lam_i, Lambda_dyn, sLambda_dyn, k0,
               title, tscale=1e3, tunit='ms'):
    TIMES = np.array(s['times']) if 'times' in s else None
    rep = {'k0': s['k0'], 'Lambda_dyn': Lambda_dyn,
           'Lambda_dyn_std': sLambda_dyn,
           'beta_eff': float(np.sum(beta_i)), 'cases': {}}
    fig, axes = plt.subplots(2, len(s['cases']), figsize=(13, 7),
                             sharex=True)
    for j, (case, c) in enumerate(s['cases'].items()):
        k1 = c['k1']
        rho = 1.0 - k0[0] / k1[0]
        srho = np.hypot(k0[1] / k1[0], k0[0] * k1[1] / k1[0] ** 2)
        tm = np.array(c['t_mid'])
        tend = np.array(c['t'])
        times = np.concatenate([[0.0], tend])
        res = {}
        for lab, rr, LL in [('', rho, Lambda_dyn),
                            ('lo', rho - srho, Lambda_dyn),
                            ('hi', rho + srho, Lambda_dyn),
                            ('Llo', rho, Lambda_dyn - sLambda_dyn),
                            ('Lhi', rho, Lambda_dyn + sLambda_dyn)]:
            _, ya = pk.solve(times, lambda s_: rr, beta_i, lam_i, LL)
            res[lab] = ya[:, 0]
        band_lo = np.minimum.reduce([res[k] for k in res])
        band_hi = np.maximum.reduce([res[k] for k in res])
        mc = np.array(c['n_avg_mc'])
        sd = np.array(c['n_avg_std'])
        st = zstats(mc, sd, res[''])
        # MC-to-PK difference relative to the combined uncertainty
        # (MC statistics + PK band from rho and Lambda uncertainties)
        half = 0.5 * (band_hi - band_lo)
        zc = (mc - res['']) / np.hypot(sd, half)
        st['rms_z_incl_pk_uncertainty'] = float(np.sqrt(np.mean(zc ** 2)))
        st['frac_within_2sigma_incl_pk'] = float(np.mean(np.abs(zc) < 2))
        # Late-time plateau: implied dynamic reactivity from prompt jump
        late = tm > 0.5 * tm[-1]
        st['plateau_mc'] = float(np.average(mc[late], weights=1 / sd[late] ** 2))
        st['plateau_pk'] = float(res[''][late].mean())
        rep['cases'][case] = {'rho_dyn': rho, 'rho_dyn_std': srho,
                              'rho_dyn_over_beta': rho / np.sum(beta_i),
                              'stats': st, 'wall_s': c['wall_s'],
                              'particles_per_s': c['particles_per_s']}
        ax = axes[0, j]
        ax.fill_between(tm * tscale, band_lo, band_hi, color='0.8',
                        label='PK, ±1σ in ρ and Λ')
        ax.plot(tm * tscale, res[''], 'k-', label='point kinetics')
        ax.errorbar(tm * tscale, mc, yerr=2 * sd, fmt='o', ms=3,
                    label='dynamic MC ±2σ')
        ax.set_title(f"{title}: ρ = {rho / np.sum(beta_i):+.3f} β_eff")
        ax.set_ylabel('n(t)/n(0), step average')
        ax.legend(fontsize=8)
        ax = axes[1, j]
        ax.fill_between(tm * tscale, (band_lo / res[''] - 1) * 100,
                        (band_hi / res[''] - 1) * 100, color='0.8')
        ax.errorbar(tm * tscale, (mc / res[''] - 1) * 100,
                    yerr=200 * sd / res[''], fmt='o', ms=3)
        ax.axhline(0, color='k', lw=0.8)
        ax.set_xlabel(f'time [{tunit}]')
        ax.set_ylabel('MC/PK − 1 [%]')
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f'{name}.png'), dpi=130)
    plt.close(fig)
    return rep


d = os.path.join(HERE, 'v3_mg_slab')
s = json.load(open(os.path.join(d, 'summary.json')))
k0, ka = s['k0'], s['k_alpha']
ALPHA = 80.0
Lam = (k0[0] / ka[0] - 1) / ALPHA
sLam = np.hypot(k0[1] / ka[0], k0[0] * ka[1] / ka[0] ** 2) / ALPHA
report['v3_mg_slab'] = pk_compare('v3_mg_slab', s, pk.BETA6, pk.LAM6, Lam,
                                  sLam, k0, '2-group slab')

d = os.path.join(HERE, 'v4_ce_pincell')
s = json.load(open(os.path.join(d, 'summary.json')))
sp = openmc.StatePoint(os.path.join(d, 'eigen_ic', 'statepoint.150.h5'))
tif = sp.get_tally(name='ifp')
num_t = tif.get_values(scores=['ifp-time-numerator']).ravel()[0]
den = tif.get_values(scores=['ifp-denominator']).ravel()[0]
sd_t = tif.get_values(scores=['ifp-time-numerator'], value='std_dev').ravel()[0]
sd_d = tif.get_values(scores=['ifp-denominator'], value='std_dev').ravel()[0]
ell = num_t / den        # = k0 * Lambda_IFP = generation time at k = 1
sell = ell * np.hypot(sd_t / num_t, sd_d / den)
rep4 = pk_compare('v4_ce_pincell', s, np.array(s['beta_i']),
                  np.array(s['lambda_i']), ell, sell, s['k0'],
                  'CE pin cell')
rep4['Lambda_IFP'] = s['Lambda_eff']
rep4['beta_i'] = s['beta_i']
rep4['lambda_i'] = s['lambda_i']
report['v4_ce_pincell'] = rep4

with open(os.path.join(OUT, 'verification_report.json'), 'w') as f:
    json.dump(report, f, indent=1)


def short(v):
    return {k: (round(x, 3) if isinstance(x, float) else x)
            for k, x in v.items()}


for k, v in report.items():
    print('==', k)
    if 'cases' in v:
        for c, r in v['cases'].items():
            print('  ', c, short(r.get('stats', r.get('n_step_avg', {}))),
                  'wall', round(r['wall_s']), 's')
    if 'times' in v:
        for t, r in v['times'].items():
            print('   t =', t, short(r))
