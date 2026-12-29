# %% [markdown]
# # Pre-release test J: why OpenMC lies below point kinetics early in the full-core case
#
# BEAVRS, two control rods on one side withdrawn at t = 0, fuel-temperature feedback off, 0-0.1 s.
# Point kinetics assumes that the power shape changes at once. In OpenMC the delayed neutrons still start where
# the old shape put them. This notebook compares the two with a third model built from static runs only.
#
# **User steps**
# 1. Start Jupyter in the folder `full_core_early_gap` (it holds the `results_*.json` files). Only `numpy` and
#    `matplotlib` are needed to look at the results; run the cells below (seconds).
# 2. To repeat the runs (about 15 h on 24 threads) after test I has been run in `../full_core_feedback`: copy `core.py`,
#    `eig.py`, `coupled.py`, `pilot_fc.py` and `channels_fd.py` from there to this folder, then
#    `python gap.py tr unif 2000 6000 4 SEED` and `python gap.py tr rod 2000 6000 4 SEED` (12 seeds each: 1101-1112, 1201-1212),
#    `python gap.py fm in SEED 500` and `fm out` (71-74), `python fine.py SEED 400` (81, 82),
#    `python gap.py tr rod 8000 24000 1 SEED 0` (1301-1312) and `python gap.py tr rod 2000 6000 2 SEED 1` (1401-1412).
# 3. Then, in this order: `python analyse_j.py`, `python analyse_fine.py`, `python tiltcheck.py`, `python checks.py`, `python late.py`.
#
# **Expected:** the uniform step agrees with point kinetics; the rod case is 15 % low in the first 5 ms and about 25 % low
# over 0-0.1 s. The matrix model gives nearly the same loss, but its power tilt is slightly too fast (one test **fails**).
# %%
import json
import numpy as np
import matplotlib.pyplot as plt
J, F, C, T, L = (json.load(open(f'results_{n}.json')) for n in ('J', 'fine', 'checks', 'tilt', 'late'))
W = ['0-5 ms', '0-20 ms', '20-50 ms', '50-100 ms', '0-100 ms']
pct = lambda x: ' '.join(f'{100*v:+6.1f}' for v in x)
# %% [markdown]
# ## Gap to point kinetics (%)
# %%
pk = np.array(J['gap rod']['pk']); model = np.array(F['5']['power']) / pk - 1
print('windows      ', W)
for c in ('unif', 'rod'): print(f'{c:5s} OpenMC', pct(J['gap ' + c]['gap']), ' errors', pct(J['gap ' + c]['se']))
print('rod   model ', pct(model))
fig, ax = plt.subplots(figsize=(8, 4.2), dpi=150); x = np.arange(5)
for c, d, col, mk, lab in (('unif', -.12, '#257de0', 'o', 'OpenMC, uniform step'), ('rod', 0, '#f47230', 's', 'OpenMC, rods withdrawn')):
    g = J['gap ' + c]; ax.errorbar(x + d, 100 * np.array(g['gap']), 100 * np.array(g['se']), fmt=mk, ms=8, lw=2, color=col, label=lab)
ax.plot(x + .12, 100 * model, 'D', ms=8, color='#00b894', label='matrix model, rods withdrawn')
ax.axhline(0, color='#666666', lw=1); ax.set_xticks(x, W); ax.set_ylabel('difference from point kinetics (%)', color='#666666')
ax.set_title('The gap appears only when the power shape changes', loc='left', color='#191919'); ax.tick_params(colors='#666666')
ax.grid(axis='y', color='#efefef'); ax.set_axisbelow(True); ax.set_ylim(-36, 18); ax.legend(frameon=False, ncols=3, loc='upper center', fontsize=8)
for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig('J_gap.png'); plt.show()
# %% [markdown]
# ## The stamped tests
# Limits: 2.5 errors, except (b), which needs more than 3. The tilt test is expected to fail.
# %%
u = J['gap unif']; z = [u['gap'][i] / u['se'][i] for i in (1, 4)]
print('(a) uniform gap / error, A and B:', np.round(z, 2)); print('(b) rods - uniform, errors     :', np.round([J['rod_minus_unif_sigma'][i] for i in (1, 4)], 2))
print('(c) assembly-size model, errors:', np.round([J['OpenMC over FM, rod']['sigma'][i] for i in (1, 4)], 2))
for k, v in F['test_sigma'].items(): print(f'5x5 model, {k:9s}: {v:+.2f} errors', 'pass' if abs(v) < 2.5 else 'FAIL')
# %% [markdown]
# ## Tilt: share of the power in the core half with the rods
# The ratio of mean powers is what the model predicts. The difference is not explained.
# %%
print('OpenMC   ', np.round(T['rod']['ratio_of_means'], 4), '+-', np.round(T['rod']['se'], 4)); print('5x5 model', np.round(F['5']['lower_half'], 4))
# %% [markdown]
# ## Region size, population and time step
# Finer regions lower the model's power towards OpenMC. The two checks of the OpenMC side show no effect, but their
# errors are too large to confirm the small limits predicted (3 % and 2 %).
# %%
print('power 0-100 ms: 1 region', round(J['fm actual starting file']['power'][4], 3), '|', {f'{n}x{n}': round(F[n]['power'][4], 3) for n in ('2', '3', '5')}, '| OpenMC', round(C['base']['power'][4], 3), '+-', round(C['base']['se'][4], 3))
for n in ('4x per step', 'half step'): print(f'{n:12s} change %', pct(C[n]['rel']), ' errors', pct(C[n]['rel_se']))
# %% [markdown]
# ## Consequence for test I, 0.1-0.3 s
# The no-feedback row of test I passed with an unsettled rod worth. With settled values point kinetics is too high in
# 0.1-0.2 s, while the matrix model agrees. This comparison was made after all results were known.
# %%
print('windows (s)', L['windows'], ' OpenMC', np.round(L['openmc'], 2), '+-', np.round(L['se'], 2))
for n in ('pk_judged', 'pk_settled', 'matrix_3x3'): print(f'{n:11s} power', np.round(L[n]['power'], 2), '+-', np.round(L[n]['err'], 2), ' OpenMC differs by', np.round(L[n]['sigma'], 1), 'errors')
