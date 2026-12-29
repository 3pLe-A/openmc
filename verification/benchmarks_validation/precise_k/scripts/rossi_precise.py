"""Step 2: delayed-critical dynamic Rossi-alpha pulses with nu divided by
the precise k (Settings.dynamic['keff'] = k_final from precise_k_summary).
Same settings as the earlier 24-replica runs (N = 30 000, 24 replicas,
census every 0.1 tau to 12 tau, fit window 2-8 tau, same IC source and
default seed -> statistically correlated with pulse_dc_r24, so the change
from that run isolates the effect of k).

Prediction for the simulated system (one-group, prompt, IFP beta and l):
    alpha_pred = ((k_true/k_used)(1 - beta) - 1)/l,   k_true = k_used = k_final
(the only k-error left is the 2-pcm sigma of k_final). Output:
rossi/<case>/pulse_dc_pk24/ and precise_k/rossi_precise_summary.json."""
import json
import os

import numpy as np

import pk_common as P

R = P.R
R.SUFFIX = '_pk24'
R.REPLICAS = 24
K = json.load(open(os.path.join(P.WORK, 'precise_k_summary.json')))
cases = os.environ.get('CASES', ' '.join(P.ICSBEP)).split()
fn = os.path.join(P.WORK, 'rossi_precise_summary.json')
out = json.load(open(fn)) if os.path.exists(fn) else {}
old = json.load(open(os.path.join(R.WORK, 'precise_k_summary.json')))
for case in cases:
    root = os.path.join(R.WORK, case)
    s = R.eigen(case, root)                       # cached IFP run
    b, sb = s['beta_eff']
    ell, sell = s['ell']
    tau = ell / b
    kf, skf = K[case]['k_final']
    pl = R.pulse(case, root, 'dc', kf, tau)
    a, sa = pl['alpha_dyn']
    # prediction (k_true/k_used = 1 +- skf/kf)
    ap = -b / ell
    sap = np.sqrt((skf / kf * (1 - b) / ell) ** 2 + (sb / ell) ** 2
                  + (ap * sell / ell) ** 2)
    am, sam = R.CASES[case][1:]
    prev = json.load(open(os.path.join(root, 'summary_r24.json')))['pulse_dc']
    row = dict(
        k_used=[kf, skf], k_used_previous=s['k0'],
        k_precise_1e8_previous=old[case]['k_precise'],
        alpha_dyn=[a, sa], alpha_pred=[ap, sap],
        z=(a - ap) / np.hypot(sa, sap),
        z_mc_only=(a - ap) / sa,
        alpha_dyn_r24_previous=prev['alpha_dyn'],
        alpha_pred_r24_previous=old[case]['alpha_pred_dc_run'],
        z_r24_previous=old[case]['z_r24'],
        delta_alpha_vs_r24=a - prev['alpha_dyn'][0],
        # alpha_new - alpha_old expected from changing k_used k0 -> kf
        delta_alpha_expected_from_k=(1 - b) / ell * (s['k0'][0] / kf - 1),
        alpha_measured=[am, sam],
        C_over_E_dyn=[a / am, abs(a / am) * np.hypot(sa / a, sam / am)],
        C_over_E_pred=[ap / am, abs(ap / am) * np.hypot(sap / ap, sam / am)],
        fit_windows=pl['alpha_fit_windows'],
        fit_windows_r24_previous=prev.get('alpha_fit_windows'),
        tau_s=tau, wall_s=pl['wall_s'],
        t_end=pl['t_end'], n_mean=pl['n_mean'], n_std=pl['n_std'],
        local_alpha=pl['local_alpha'])
    # fit-window z against the prediction
    row['fit_windows_z'] = {w: (v[0] - ap) / np.hypot(v[1], sap)
                            for w, v in pl['alpha_fit_windows'].items()}
    out[case] = row
    print(case, f"alpha_dyn {a:.4e} +- {sa:.2e}  pred {ap:.4e} +- {sap:.2e}  "
          f"z {row['z']:+.2f} (prev {row['z_r24_previous']:+.2f})  "
          f"C/E {row['C_over_E_dyn'][0]:.3f}  wall {pl['wall_s']}", flush=True)
    json.dump(out, open(fn, 'w'), indent=1)
