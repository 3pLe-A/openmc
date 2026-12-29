"""Collect results of steps 1-4, make plots and benchmark_validation.json.
Run on the workstation from $OPENMC_TD_ROOT/benchmarks_validation (env openmc-td)."""
import glob
import json
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

B = os.path.expandvars('$OPENMC_TD_ROOT/benchmarks_validation')
OUT = os.path.join(B, 'deliver')
os.makedirs(OUT, exist_ok=True)
report = {}

# ---------------- step 1
for sub in ('', '1thread'):
    f = os.path.join(B, 'nonreg_eig', sub, 'summary.json')
    if os.path.exists(f):
        report['nonreg_eig' + ('_1thread' if sub else '_24threads')] = json.load(open(f))

# ---------------- step 2 (asv)
H = {'develop': '18473d27', 'dynamic': '7ee136d1'}
perf = {}
for mdir in sorted(glob.glob(os.path.join(B, 'perf/.asv/results/ws_*'))):
    rep = os.path.basename(mdir)
    for lab, h in H.items():
        fs = glob.glob(os.path.join(mdir, f'{h}-existing*.json'))
        if not fs:
            continue
        d = json.load(open(fs[0]))
        cols = d['result_columns']
        for name, val in d['results'].items():
            if '.track_' not in name:
                continue
            r = dict(zip(cols, val))
            params = r.get('params') or [[]]
            for p, v in zip(params[0], r['result'] or []):
                bench, metric = name.split('.')[1], name.split('.track_')[1]
                perf.setdefault(bench, {}).setdefault(metric, {}).setdefault(
                    p, {}).setdefault(lab, []).append(v)
ratios = {}
for bench, md in perf.items():
    for metric in ('transport_time', 'elapsed_wall', 'calc_rate_active', 'max_rss_kb'):
        for p, dd in md.get(metric, {}).items():
            a = np.array([x for x in dd.get('develop', []) if x is not None], float)
            b = np.array([x for x in dd.get('dynamic', []) if x is not None], float)
            a, b = a[np.isfinite(a)], b[np.isfinite(b)]
            if len(a) == 0 or len(b) == 0:
                continue
            ratio = b.mean() / a.mean()
            # spread: relative std of the run-to-run values, combined
            sr = ratio * np.hypot(a.std(ddof=1) / a.mean() if len(a) > 1 else 0,
                                  b.std(ddof=1) / b.mean() if len(b) > 1 else 0)
            ratios.setdefault(bench, {}).setdefault(metric, {})[p] = {
                'develop': a.tolist(), 'dynamic': b.tolist(),
                'ratio_dynamic_over_develop': ratio, 'ratio_spread_1sigma': sr,
                'develop_rel_spread': float(a.std(ddof=1) / a.mean()) if len(a) > 1 else None,
                'dynamic_rel_spread': float(b.std(ddof=1) / b.mean()) if len(b) > 1 else None}
report['perf'] = ratios
if ratios:
    fig, ax = plt.subplots(figsize=(10, 4.5))
    names = sorted(ratios)
    for k, (p, mk) in enumerate([('(1, None)', 'o'), ('(24, None)', 's')]):
        y = [ratios[n].get('transport_time', {}).get(p, {}).get('ratio_dynamic_over_develop', np.nan) for n in names]
        e = [ratios[n].get('transport_time', {}).get(p, {}).get('ratio_spread_1sigma', np.nan) for n in names]
        ax.errorbar(np.arange(len(names)) + 0.15 * (k - 0.5), y, yerr=e, fmt=mk,
                    label=f'threads={p.strip("()").split(",")[0]}')
    ax.axhline(1, color='k', lw=0.8)
    ax.set_xticks(range(len(names)), names, rotation=30, ha='right')
    ax.set_ylabel('transport time ratio dynamic-mc / develop')
    ax.set_title('ASV openmc-performance-bench subset (mean of repeats, ±1σ run-to-run)')
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'perf_ratios.png'), dpi=130)

# ---------------- step 3 (rossi)
ross = {}
for f in sorted(glob.glob(os.path.join(B, 'rossi/*/summary.json'))):
    s = json.load(open(f))
    ross[s['case']] = s
report['rossi'] = {c: {k: v for k, v in s.items() if not k.startswith('pulse_')} |
                   {f'pulse_{l}': {k: v for k, v in s[f'pulse_{l}'].items()
                                   if k in ('alpha_dyn', 'alpha_replicas', 'keff_scaling',
                                            'fit_window_s', 'dt_s', 'n_steps', 'wall_s',
                                            'N', 'replicas')}
                      for l in ('dc', 'asis')}
                   for c, s in ross.items()}
if ross:
    n = len(ross)
    fig, axes = plt.subplots(2, n, figsize=(4 * n, 7), squeeze=False)
    for j, (c, s) in enumerate(ross.items()):
        for lab, col in (('dc', 'C0'), ('asis', 'C1')):
            p = s[f'pulse_{lab}']
            t = np.array(p['t_end']) * 1e6
            axes[0, j].errorbar(t, p['n_mean'], yerr=p['n_std'], fmt='.', ms=3, color=col,
                                label=f'dynamic ({lab})')
            a = p['alpha_dyn'][0]
            tw = np.array(p['fit_window_s']) * 1e6
            axes[1, j].plot(t, -np.array(p['local_alpha']), '.', color=col, ms=3)
            axes[1, j].axhline(-a, color=col, lw=1)
            axes[1, j].axhline(-s[f'alpha_ifp_{lab}'][0], color=col, ls='--', lw=1)
        axes[0, j].set_yscale('log')
        for ax in axes[:, j]:
            ax.axvspan(*tw, color='0.9')
        axes[1, j].axhline(-s['alpha_measured'][0], color='k', lw=1.5, label='measured')
        axes[1, j].set_ylim(0, 2.0 * abs(s['alpha_measured'][0]))
        axes[0, j].set_title(c)
        axes[1, j].set_xlabel('t [µs]')
        axes[0, j].legend(fontsize=7)
        axes[1, j].legend(fontsize=7)
    axes[0, 0].set_ylabel('n(t)/n(0)')
    axes[1, 0].set_ylabel('−d ln n/dt [1/s] (solid: fit, dashed: IFP)')
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'rossi_alpha_decay.png'), dpi=130)

    fig, ax = plt.subplots(figsize=(8, 4.5))
    rows = json.load(open(os.path.join(B, 'rossi/table_rows.json')))
    cs = [c for c in ('godiva', 'jezebel', 'flattop25', 'flattoppu', 'flattop23') if c in rows]
    x = np.arange(len(cs))
    for k, (key, lab) in enumerate([('ce_dyn', 'dynamic MC, 24 replicas, corrected to k=1 (precise k)'),
                                    ('ce_ifp', 'IFP −β_eff/ℓ')]):
        ax.errorbar(x + 0.12 * (k - 0.5), [rows[c][key][0] for c in cs],
                    yerr=[rows[c][key][1] for c in cs], fmt='os'[k], label=lab)
    ax.axhline(1, color='k', lw=0.8)
    ax.set_xticks(x, cs)
    ax.set_ylabel('C/E (α at delayed critical)')
    ax.set_title('Rossi-α: calculation / measurement (ENDF/B-VIII.0)')
    ax.legend(fontsize=8)
    fig.tight_layout()
    report['rossi_final'] = rows
    for c in cs:
        f = os.path.join(B, f'rossi/{c}/summary_r24.json')
        if os.path.exists(f):
            report['rossi'][c]['pulse_dc_r24'] = {k: v for k, v in json.load(open(f))['pulse_dc'].items()
                                                 if k in ('alpha_dyn', 'alpha_replicas', 'alpha_fit_windows',
                                                          'wall_s', 'N', 'replicas')}
    for f in ('prompt_k_summary.json', 'precise_k_summary.json'):
        report['rossi_' + f.replace('_summary.json', '')] = json.load(open(os.path.join(B, 'rossi', f)))
    fig.savefig(os.path.join(OUT, 'rossi_alpha_CE.png'), dpi=130)

# ---------------- step 4 (stationarity)
st = {}
for f in sorted(glob.glob(os.path.join(B, 'stationarity/*/*/summary.json'))):
    s = json.load(open(f))
    st[f"{s['case']} Λ={s['Lambda_nominal']:.0e}"] = s
report['stationarity'] = {k: {
    'k0': s['k0'], 'Lambda_from_transient': s['stationary']['Lambda_from_transient'],
    'T': s['stationary']['T'],
    'neutron': {kk: s['stationary']['neutron'][kk] for kk in
                ('slope_per_s', 'slope_std', 'z', 'rel_change_over_T', 'rel_change_std',
                 'last_minus_first_quarter')},
    'precursor': {kk: s['stationary']['precursor'][kk] for kk in
                  ('slope_per_s', 'slope_std', 'z', 'rel_change_over_T', 'rel_change_std',
                   'last_minus_first_quarter')},
    'C_over_n_initial': s['stationary']['C_over_n_initial'],
    'C_over_n_equilibrium': s['stationary']['C_over_n_exact_1region'],
    'convergence_chi2_ndf_last5': s['convergence']['chi2_ndf_shape'][-5:],
    'convergence_mean_position_last': s['convergence']['mean_position_minus_fundamental'][-1],
    'walls': {kk: s.get(kk) for kk in ('eigen_wall_s', 'stationary_wall_s', 'convergence_wall_s')},
} for k, s in st.items()}
if st:
    n = len(st)
    fig, axes = plt.subplots(2, n, figsize=(3.2 * n, 6.5), squeeze=False)
    for j, (k, s) in enumerate(st.items()):
        A = s['stationary']
        T = A['T']
        axes[0, j].errorbar(np.array(A['t_mid']) / T, A['neutron']['mean'],
                            yerr=A['neutron']['std'], fmt='.', ms=3, label='n')
        axes[0, j].errorbar(np.array(A['t_end']) / T, A['precursor']['mean'],
                            yerr=A['precursor']['std'], fmt='.', ms=3, label='C')
        axes[0, j].axhline(1, color='k', lw=0.8)
        axes[0, j].set_title(k.replace(' ', '\n'), fontsize=8)
        axes[0, j].set_xlabel(f't / T  (T={T:g} s)', fontsize=8)
        axes[0, j].set_ylim(0.9, 1.1)
        axes[0, j].legend(fontsize=7)
        C = s['convergence']
        chi = [x if x is not None else np.nan for x in C['chi2_ndf_shape']]
        axes[1, j].loglog(np.array(C['t_end']) / s['Lambda_nominal'], chi, 'o-', ms=3)
        axes[1, j].axhline(1, color='k', lw=0.8)
        axes[1, j].set_xlabel('t / Λ', fontsize=8)
    axes[0, 0].set_ylabel('population / initial')
    axes[1, 0].set_ylabel('χ²/ndf shape vs fundamental')
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'stationarity.png'), dpi=130)

# k0-estimate sensitivity run (nu divided by the IC's k0 instead of exact 1)
f = os.path.join(B, 'stationarity_k0est/PUa-1-0-SL_L1e-06/summary.json')
if os.path.exists(f):
    s = json.load(open(f))
    beta, lam = 0.0065, 0.08
    k0, sk0 = s['k0']
    rho = 1.0 - k0                      # rho_dyn = 1 - k0/k_true, k_true = 1
    jump = beta / (beta - rho)          # prompt-jump level relative to C
    A = s['stationary']
    report['stationarity_k0_estimate_case'] = {
        'k0': [k0, sk0], 'rho_dyn_pcm': rho * 1e5, 'rho_dyn_std_pcm': sk0 * 1e5,
        'predicted_n_over_equilibrium_with_C': jump,
        'predicted_precursor_slope_per_s': lam * (jump - 1),
        'observed_precursor_slope_per_s': [A['precursor']['slope_per_s'], A['precursor']['slope_std']],
        'observed_neutron_mean_level': float(np.mean(A['neutron']['mean'])),
        'C_over_n_initial': A['C_over_n_initial'],
        'C_over_n_equilibrium': A['C_over_n_exact_1region'],
        'T': A['T']}

json.dump(report, open(os.path.join(OUT, 'benchmark_validation.json'), 'w'), indent=1,
          default=float)
print('written', OUT)
