"""Combine the independent-seed k runs and check the realism of the
batch-statistics sigma.

Per case:
  k_i +- s_i     combined (collision/absorption/track-length) k of seed run i
  k_comb         inverse-variance mean, s_comb = (sum 1/s_i^2)^-1/2
  chi2/dof       sum (k_i - k_comb)^2/s_i^2 / (n-1); its square root (Birge
                 ratio) estimates sigma_true/sigma_reported. With n = 8 the
                 95 % range for a correct sigma is about 0.47-1.42.
  s_final        s_comb * max(1, Birge ratio)  (inflated only if needed)
  grouping       sigma of the mean of the generation k when consecutive
                 active batches are grouped in blocks of g = 1..64,
                 relative to g = 1, averaged over the seeds (> 1 would
                 indicate inter-batch correlation the batch sigma misses).
Writes precise_k/precise_k_summary.json and precise_k/k_seed_spread.png."""
import json
import os

import numpy as np
import openmc
from scipy import stats

import pk_common as P

plan = json.load(open(os.path.join(P.WORK, 'plan.json')))
out = {}
for case in plan:
    rows = []
    for i in range(plan[case]['n_seeds']):
        d = os.path.join(P.WORK, 'runs', case, f's{i}')
        if not os.path.exists(os.path.join(d, 'run.json')):
            continue
        rj = json.load(open(os.path.join(d, 'run.json')))
        with openmc.StatePoint(os.path.join(
                d, f"statepoint.{rj['batches']}.h5")) as f:
            k = f.keff
            kg = np.asarray(f.k_generation)[rj['inactive']:]
            H = np.asarray(f.entropy)
        rows.append(dict(seed=rj['seed'], k=[k.n, k.s], wall_s=rj['wall_s'],
                         kg=kg, H=H, active=len(kg),
                         histories=len(kg) * rj['particles']))
    if len(rows) < 2:
        continue
    k = np.array([r['k'][0] for r in rows])
    s = np.array([r['k'][1] for r in rows])
    w = 1 / s ** 2
    kc = np.sum(w * k) / np.sum(w)
    sc = 1 / np.sqrt(np.sum(w))
    n = len(k)
    chi2 = float(np.sum((k - kc) ** 2 * w))
    birge = np.sqrt(chi2 / (n - 1))
    p_chi2 = float(stats.chi2.sf(chi2, n - 1))
    # blocking analysis on generation k
    gs = [g for g in (1, 2, 4, 8, 16, 32, 64) if min(r['active'] for r in rows) // g >= 8]
    ratios = []
    for r in rows:
        kg = r['kg']
        base = kg.std(ddof=1) / np.sqrt(len(kg))
        rr = []
        for g in gs:
            m = len(kg) // g
            b = kg[:m * g].reshape(m, g).mean(axis=1)
            rr.append(b.std(ddof=1) / np.sqrt(m) / base)
        ratios.append(rr)
    ratios = np.array(ratios)
    # generation-k lag-1 autocorrelation (pooled)
    ac1 = float(np.mean([np.corrcoef(r['kg'][:-1], r['kg'][1:])[0, 1] for r in rows]))
    out[case] = dict(
        k_seeds=k.tolist(), s_seeds=s.tolist(),
        seeds=[r['seed'] for r in rows],
        k_comb=[kc, sc], chi2=chi2, dof=n - 1, birge_ratio=birge,
        p_chi2=p_chi2, sample_std_of_k=float(k.std(ddof=1)),
        mean_reported_s=float(np.mean(s)),
        s_final=float(sc * max(1.0, birge)),
        k_final=[kc, float(sc * max(1.0, birge))],
        blocking_g=gs, blocking_ratio_mean=ratios.mean(axis=0).tolist(),
        blocking_ratio_std=(ratios.std(axis=0, ddof=1) / np.sqrt(len(rows))).tolist(),
        gen_k_lag1_autocorr=ac1,
        histories_active=int(sum(r['histories'] for r in rows)),
        particles_per_batch=plan[case]['particles'],
        inactive=plan[case]['inactive'], active_per_seed=plan[case]['active'],
        wall_s_total=float(sum(r['wall_s'] for r in rows)),
        wall_s_per_seed=[r['wall_s'] for r in rows])
    o = out[case]
    print(f"{case:12s} k = {kc:.6f} +- {sc*1e5:.2f} pcm  birge {birge:.2f} "
          f"(p={p_chi2:.2f})  sd(k_i) {o['sample_std_of_k']*1e5:.2f} vs "
          f"<s_i> {o['mean_reported_s']*1e5:.2f} pcm  blocking "
          f"{np.round(o['blocking_ratio_mean'], 2)}  ac1 {ac1:.3f}  "
          f"N {o['histories_active']:.3g}  wall {o['wall_s_total']:.0f} s",
          flush=True)

json.dump(out, open(os.path.join(P.WORK, 'precise_k_summary.json'), 'w'), indent=1)

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

cases = list(out)
fig, axes = plt.subplots(2, (len(cases) + 1) // 2, figsize=(4 * ((len(cases) + 1) // 2), 7))
for ax, case in zip(axes.ravel(), cases):
    o = out[case]
    kc, sc = o['k_comb']
    x = np.arange(len(o['k_seeds']))
    ax.axhspan((kc - sc - kc) * 1e5, (kc + sc - kc) * 1e5, color='0.8',
               label='combined ±1σ')
    ax.errorbar(x, (np.array(o['k_seeds']) - kc) * 1e5,
                yerr=np.array(o['s_seeds']) * 1e5, fmt='o', ms=4,
                label='seed runs ±1σ')
    ax.axhline(0, color='k', lw=0.8)
    ax.set_title(f"{case}: k = {kc:.6f} ± {sc*1e5:.1f} pcm\n"
                 f"Birge {o['birge_ratio']:.2f}, χ²/{o['dof']} p = {o['p_chi2']:.2f}",
                 fontsize=9)
    ax.set_xlabel('seed run')
    ax.set_ylabel('k − k_comb [pcm]')
for ax in axes.ravel()[len(cases):]:
    ax.axis('off')
axes.ravel()[0].legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(P.WORK, 'k_seed_spread.png'), dpi=130)

fig, ax = plt.subplots(figsize=(6, 4))
for case in cases:
    o = out[case]
    ax.errorbar(o['blocking_g'], o['blocking_ratio_mean'],
                yerr=o['blocking_ratio_std'], marker='o', ms=3, label=case)
ax.axhline(1, color='k', lw=0.8)
ax.set_xscale('log', base=2)
ax.set_xlabel('block size g [batches]')
ax.set_ylabel('σ(blocked) / σ(batch)')
ax.set_title('Batch-correlation check (generation k)')
ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(P.WORK, 'k_blocking.png'), dpi=130)
