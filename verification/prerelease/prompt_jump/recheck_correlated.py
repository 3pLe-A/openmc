"""Replica-level recheck of earlier multi-step significances (no new runs).

Earlier analyses combined census steps of one transient as if they were
independent: an inverse-variance weighted late-time plateau with
sigma = 1/sqrt(sum 1/sigma_k^2), and rms/mean z over steps. Census steps of a
replica are strongly positively correlated, so these understate the error of
a plateau and overstate the meaning of a mean z.

Replica-level replacements used here:
* plateau: mean of the late steps *within each replica*, then mean +- sem
  over replicas (t with R-1 dof);
* mean offset: per replica D_r = mean_k (n_rk / y_k - 1) over all steps,
  then mean +- sem (t with R-1 dof) - the replica-level analogue of the
  "mean z";
* Hotelling T^2 with the full covariance only where R - 1 > K (not the
  case for any of these runs: 10 replicas, 16-48 steps).
The per-step z (and their rms) are unaffected marginally and are kept.
"""
import json
import os
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, os.path.expandvars('$OPENMC_SRC'))
from openmc.lib.dynamic import DynamicResults  # noqa: E402

H = os.path.expandvars('$OPENMC_TD_ROOT')
V = os.path.join(H, 'verification')
PK = os.path.join(H, 'benchmarks_validation', 'precise_k')


def runs():
    for dg in ('dg1', 'dg6'):
        s = json.load(open(f'{V}/v1_mg_infinite_{dg}/summary.json'))
        for c in ('p03', 'm05', 'p12'):
            cc = s['cases'][c]
            yield (f'V1 {dg} {c}', f'{V}/v1_mg_infinite_{dg}/{c}/dynamic.h5',
                   cc['n_avg_mc'], cc['n_avg_exact'], None, None)
    s = json.load(open(f'{V}/v3_mg_slab/summary.json'))
    for c in ('pos', 'neg'):
        cc = s['cases'][c]
        yield (f'V3 {c}', f'{V}/v3_mg_slab/transient_{c}/dynamic.h5',
               cc['n_avg_mc'], cc['pk_n_avg'], cc['pk_n_avg_rho_lo'], cc['pk_n_avg_rho_hi'])
    # V4: summary.json holds the first-pass PK with the *static* reactivity;
    # the verification report used rho_dyn = 1 - k0/k1 and Lambda_dyn.
    # Rebuild that reference here.
    sys.path.insert(0, V)
    import pk
    s = json.load(open(f'{V}/v4_ce_pincell/summary.json'))
    vr = json.load(open(f'{V}/results/verification_report.json'))['v4_ce_pincell']
    tt = np.array(s['times'])
    for c in ('minus50ppm', 'plus50ppm'):
        cc = s['cases'][c]
        r, sr = vr['cases'][c]['rho_dyn'], vr['cases'][c]['rho_dyn_std']
        f = lambda rr: pk.solve(tt, lambda st: rr, s['beta_i'], s['lambda_i'],
                                vr['Lambda_dyn'])[1][:, 0]
        yield (f'V4 {c} (rho_dyn)', f'{V}/v4_ce_pincell/transient_{c}/dynamic.h5',
               cc['n_avg_mc'], f(r), f(r - sr), f(r + sr))
    s = json.load(open(f'{PK}/pincell_precise_summary.json'))
    for c in ('minus50ppm', 'plus50ppm'):
        cc = s['cases'][c]
        yield (f'precise-k pin {c}', f'{PK}/pincell/transient_{c}/dynamic.h5',
               cc['n_avg_mc'], cc['pk'], cc['pk_lo'], cc['pk_hi'])


def analyze(name, f, stored_mc, y, lo, hi):
    res = DynamicResults.from_hdf5(f)
    X = res['neutron_density']
    R, K = X.shape
    y = np.asarray(y, float)
    m = X.mean(0)
    sd = X.std(0, ddof=1) / np.sqrt(R)
    assert np.allclose(m, stored_mc, rtol=1e-10), f'{name}: data != stored mean'
    tm = res.midpoints
    late = tm > 0.5 * tm[-1]
    band = None if lo is None else 0.5 * np.abs(np.asarray(hi) - np.asarray(lo))
    z = (m - y) / sd
    out = {'R': int(R), 'K': int(K),
           'rms_z_steps': float(np.sqrt(np.mean(z**2))),
           'mean_z_steps': float(np.mean(z)),
           'max_abs_z_steps': float(np.max(np.abs(z)))}
    # old plateau (as in analyze_all.py / pincell_precise.py)
    w = 1 / sd[late]**2
    p_old = float(np.sum(w * m[late]) / np.sum(w))
    s_old = float(1 / np.sqrt(np.sum(w)))
    # replica-level plateau
    pr = X[:, late].mean(1)
    p_new, s_new = float(pr.mean()), float(pr.std(ddof=1) / np.sqrt(R))
    y_pl = float(y[late].mean())
    sy = float(band[late].mean()) if band is not None else 0.0
    t_mc = (p_new - y_pl) / s_new
    out.update({
        'plateau_old': [p_old, s_old], 'plateau_new': [p_new, s_new],
        'sigma_ratio_new_over_old': s_new / s_old,
        'plateau_ref': y_pl, 'plateau_ref_band': sy,
        'z_plateau_old_mc_only': (p_old - y_pl) / s_old,
        't_plateau_new_mc_only': t_mc,
        'p_plateau_new_mc_only': float(2 * stats.t.sf(abs(t_mc), R - 1)),
        'z_plateau_new_incl_band': (p_new - y_pl) / np.hypot(s_new, sy)})
    # replica-level mean relative offset over all steps
    D = (X / y - 1).mean(1)
    t_d = D.mean() / (D.std(ddof=1) / np.sqrt(R))
    out.update({'mean_rel_offset': [float(D.mean()), float(D.std(ddof=1) / np.sqrt(R))],
                't_mean_offset': float(t_d),
                'p_mean_offset': float(2 * stats.t.sf(abs(t_d), R - 1))})
    if band is not None:
        # offset including a common PK shift of one band width (fully correlated)
        rb = float(np.mean(band / y))
        out['t_mean_offset_incl_band'] = float(D.mean() / np.hypot(
            D.std(ddof=1) / np.sqrt(R), rb))
    out['hotelling'] = 'n/a (R-1 <= K)' if R - 1 <= K else 'possible'
    return out


if __name__ == '__main__':
    rep = {}
    for args in runs():
        rep[args[0]] = analyze(*args)
        o = rep[args[0]]
        print(f"{args[0]:32s} R={o['R']:2d} K={o['K']:2d} | plateau old "
              f"{o['plateau_old'][0]:.4f}±{o['plateau_old'][1]:.4f} "
              f"(z {o['z_plateau_old_mc_only']:+.2f}) new {o['plateau_new'][0]:.4f}"
              f"±{o['plateau_new'][1]:.4f} (×{o['sigma_ratio_new_over_old']:.2f}; "
              f"t {o['t_plateau_new_mc_only']:+.2f}, p {o['p_plateau_new_mc_only']:.3f}; "
              f"incl band {o['z_plateau_new_incl_band']:+.2f}) ref {o['plateau_ref']:.4f} | "
              f"mean z(steps) {o['mean_z_steps']:+.2f} -> offset "
              f"{o['mean_rel_offset'][0]*100:+.2f}±{o['mean_rel_offset'][1]*100:.2f}% "
              f"t {o['t_mean_offset']:+.2f} p {o['p_mean_offset']:.3f}")
    json.dump(rep, open(sys.argv[1] if len(sys.argv) > 1 else 'recheck_correlated.json',
                        'w'), indent=1)
