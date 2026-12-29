"""Plots for step 2: alpha_dyn / alpha_pred before and after the precise k,
C/E vs measurement, and fit-window sensitivity. -> precise_k/rossi_precise.png"""
import json
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

W = os.path.expandvars('$OPENMC_TD_ROOT/benchmarks_validation/precise_k')
r = json.load(open(os.path.join(W, 'rossi_precise_summary.json')))
cases = list(r)
x = np.arange(len(cases))
fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))

ax = axes[0]
zo = [r[c]['z_r24_previous'] for c in cases]
zn = [r[c]['z'] for c in cases]
ax.bar(x - 0.18, zo, 0.36, label='r24: ν/k0(IFP run), pred. corrected with 1e8 k')
ax.bar(x + 0.18, zn, 0.36, label='pk24, ν/k precise (1.6e9 hist.)')
ax.axhspan(-1, 1, color='0.9', zorder=0)
ax.axhline(0, color='k', lw=0.8)
ax.set_xticks(x, cases)
ax.set_ylabel('z = (α_dyn − α_pred)/σ')
ax.set_title('Dynamic vs IFP one-point prediction')
ax.legend(fontsize=8)

ax = axes[1]
for off, key, lab in ((-0.15, 'C_over_E_dyn', 'α_dyn (precise k)'),
                      (0.15, 'C_over_E_pred', 'α_IFP = −β_eff/ℓ')):
    v = np.array([r[c][key] for c in cases])
    ax.errorbar(x + off, v[:, 0], yerr=v[:, 1], fmt='o', capsize=3, label=lab)
ax.axhline(1, color='k', lw=0.8)
ax.set_xticks(x, cases)
ax.set_ylabel('C/E (delayed-critical Rossi-α)')
ax.set_title('Comparison with measurement')
ax.legend(fontsize=8)

ax = axes[2]
wins = list(r[cases[0]]['fit_windows'])
for j, c in enumerate(cases):
    ap = r[c]['alpha_pred'][0]
    v = np.array([r[c]['fit_windows'][w] for w in wins])
    ax.errorbar(np.arange(len(wins)) + 0.06 * (j - 2), v[:, 0] / ap,
                yerr=v[:, 1] / abs(ap), marker='o', ms=3, capsize=2, label=c)
ax.axhline(1, color='k', lw=0.8)
ax.set_xticks(np.arange(len(wins)), wins)
ax.set_xlabel('fit window')
ax.set_ylabel('α_dyn / α_pred')
ax.set_title('Fit-window sensitivity (precise-k runs)')
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(W, 'rossi_precise.png'), dpi=130)
