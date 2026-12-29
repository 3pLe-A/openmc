"""Markdown tables for BENCHMARK_VALIDATION.md (steps 2-3)."""
import json
import os

import numpy as np

B = os.path.expandvars('$OPENMC_TD_ROOT/benchmarks_validation')
CASES = ['godiva', 'jezebel', 'flattop25', 'flattoppu', 'flattop23']
NAMES = {'godiva': 'Godiva (HMF-001/1)', 'jezebel': 'Jezebel (PMF-001)',
         'flattop25': 'Flattop-25 (HMF-028)', 'flattoppu': 'Flattop-Pu (PMF-006)',
         'flattop23': 'Flattop-23 (UMF-006)'}
pk = json.load(open(f'{B}/rossi/prompt_k_summary.json'))
f5 = lambda v: f"{v[0] / 1e5:.3f} ± {v[1] / 1e5:.3f}"
pkp = json.load(open(f'{B}/rossi/precise_k_summary.json'))
print('| Assembly | k0 (IFP run, 1.25e7 hist.) | k (1e8 hist.) | β_eff (IFP) | ℓ = k0Λ (ns) | α predicted for the ν/k0 run | α_dyn (8 rep.) | α_dyn (24 rep.) | z (24 rep.) |')
print('|---|---|---|---|---|---|---|---|---|')
rows = {}
for c in CASES:
    s = json.load(open(f'{B}/rossi/{c}/summary.json'))
    s24 = json.load(open(f'{B}/rossi/{c}/summary_r24.json'))
    q = pkp[c]
    ell, b = s['ell'][0], s['beta_eff'][0]
    pred = q['alpha_pred_dc_run']
    d8, d24 = s['pulse_dc']['alpha_dyn'], s24['pulse_dc']['alpha_dyn']
    z = (d24[0] - pred[0]) / np.hypot(d24[1], pred[1])
    # dynamic result corrected to delayed critical with the precise k
    r = q['k_precise'][0] / s['k0'][0]
    corr = (r - 1) * (1 - b) / ell
    sc = q['k_precise'][1] / s['k0'][0] * (1 - b) / ell
    dyn_dc = [d24[0] - corr, np.hypot(d24[1], sc)]
    m = s['alpha_measured']
    ce = lambda a: (a[0] / m[0], abs(a[0] / m[0]) * np.hypot(a[1] / a[0], m[1] / m[0]))
    rows[c] = dict(z=z, pred=pred, d24=d24, d8=d8, dyn_dc=dyn_dc, corr=corr,
                   ce_dyn=ce(dyn_dc), ce_ifp=ce(s['alpha_ifp_dc']), meas=m,
                   ifp=s['alpha_ifp_dc'])
    print(f"| {NAMES[c]} | {s['k0'][0]:.5f} ± {s['k0'][1]:.5f} | {q['k_precise'][0]:.5f} ± {q['k_precise'][1]:.5f} | "
          f"{b:.5f} ± {s['beta_eff'][1]:.5f} | {ell * 1e9:.2f} | {f5(pred)} | {f5(d8)} | {f5(d24)} | {z:+.2f} |")
print('\nDelayed critical, vs measurement (α in 10⁵ s⁻¹):\n')
print('| Assembly | α measured | α_IFP = −β_eff/ℓ | α_dyn corrected to k = 1 | correction | C/E IFP | C/E dynamic |')
print('|---|---|---|---|---|---|---|')
for c in CASES:
    w = rows[c]
    print(f"| {NAMES[c]} | {f5(w['meas'])} | {f5(w['ifp'])} | {f5(w['dyn_dc'])} | {w['corr'] / 1e5:+.3f} | "
          f"{w['ce_ifp'][0]:.3f} ± {w['ce_ifp'][1]:.3f} | {w['ce_dyn'][0]:.3f} ± {w['ce_dyn'][1]:.3f} |")
print()
print('| Assembly | α_IFP,asis | α_dyn,asis (8 rep.) | z (incl. σ_k0) | k_p (no delayed) | β_eff = 1 − k_p/k0 | α = −β/ℓ from k_p |')
print('|---|---|---|---|---|---|---|')
for c in CASES:
    s = json.load(open(f'{B}/rossi/{c}/summary.json'))
    p = pk[c]
    print(f"| {NAMES[c]} | {f5(s['alpha_ifp_asis'])} | {f5(s['pulse_asis']['alpha_dyn'])} | {s['z_dyn_vs_ifp_asis']:+.2f} | "
          f"{p['k_p'][0]:.5f} ± {p['k_p'][1]:.5f} | {p['beta_eff_prompt_method'][0]:.5f} ± {p['beta_eff_prompt_method'][1]:.5f} | {f5(p['alpha_dc_prompt_method'])} |")
print('\nFit-window sensitivity, dc runs (8 replicas), α in 10⁵ s⁻¹:\n')
print('| Assembly | 1–6 τ | 2–8 τ (used) | 3–10 τ | 4–12 τ |')
print('|---|---|---|---|---|')
for c in CASES:
    s = json.load(open(f'{B}/rossi/{c}/summary.json'))
    w = s['pulse_dc']['alpha_fit_windows']
    print(f"| {NAMES[c]} | " + ' | '.join(f5(w[k]) for k in ('1-6tau', '2-8tau', '3-10tau', '4-12tau')) + ' |')
json.dump(rows, open(f'{B}/rossi/table_rows.json', 'w'), indent=1, default=float)

# perf
r = json.load(open(f'{B}/deliver/benchmark_validation.json'))['perf']
print('\n| Model | metric | threads | develop (s) | dynamic-mc (s) | ratio of medians | ratio of means ± spread |')
print('|---|---|---|---|---|---|---|')
for b in sorted(r):
    for met in ('transport_time', 'elapsed_wall'):
        if met == 'elapsed_wall' and 'transport_time' in r[b]:
            continue
        for p, d in sorted(r[b].get(met, {}).items()):
            a, c = np.array(d['develop']), np.array(d['dynamic'])
            print(f"| {b} | {met} | {p.strip('()').split(',')[0]} | {', '.join(f'{x:.3g}' for x in a)} | "
                  f"{', '.join(f'{x:.3g}' for x in c)} | {np.median(c) / np.median(a):.3f} | "
                  f"{d['ratio_dynamic_over_develop']:.3f} ± {d['ratio_spread_1sigma']:.3f} |")
print('\n| Model | threads | max RSS ratio |')
print('|---|---|---|')
for b in sorted(r):
    for p, d in sorted(r[b].get('max_rss_kb', {}).items()):
        print(f"| {b} | {p.strip('()').split(',')[0]} | {d['ratio_dynamic_over_develop']:.4f} |")
