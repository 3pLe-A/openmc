# %% [markdown]
# # Pre-release test I: fuel-temperature feedback on a full core
#
# BEAVRS, 1544 regions, continuous energy, coupled to COMSOL 6.2 (or a finite-volume stand-in)
# after every time step. Two control rods on one side are withdrawn at t = 0.
#
# **User steps**
# 1. Start Jupyter in `$OPENMC_TD_ROOT/prerelease/full_core_feedback`, kernel `openmc-td`.
# 2. To look at results, run the cells below (seconds).
# 3. To repeat the runs (about 12 h): set `BEAVRS_XML`, then `python fc_prod.py static` (it starts from a pilot
#    state that is not included; make your own with `eig.py`), start `python comsol_server.py XCH 1544 channels.mph` in
#    an environment with COMSOL and MPh, and run `python fc_prod.py tr space comsol 2000 6000 REPS SEED XCH` (also
#    `null`; `off` and `mean` use `fd` and no server). Then `python analyze_i.py` and `python bal.py`.
#
# **Expected:** null = 1; without feedback the power reaches about 10 times the start; feedback
# holds it at 2.5 times. The reactivity balance (criterion 5) **fails**: the point model's
# Doppler effect is too strong, because two static reference runs had not settled (last cell).
# %%
import json
from IPython.display import Image, display
R = json.load(open('results_I.json'))
# %% [markdown]
# ## Power in the windows 0-0.1, 0.1-0.2, 0.2-0.3 s (errors: spread between replicas)
# %%
for k, v in R['windows'].items():
    print(f"{k:6s} n={v['n']:2d}", '  '.join(f'{m:.3f}+-{s:.3f}' for m, s in zip(v['mean'], v['se'])),
          '| PK', [round(x, 3) for x in R['pk'][k]['mean']] if k in R['pk'] else 1)
display(Image('I_power.png'))
# %% [markdown]
# ## Checks: region sum, null, comparisons, reactivity balance
# %%
print('region sum', R['1_region_sum_max'], '| null', R['2_null'])
print('no feedback vs PK', R['3_off_vs_pk']); print('regional vs PK', R['4_space_vs_pk'])
b = R['5_balance']['power_squared']
print(f"with final temperatures: static {b['static_total_pcm']:.0f} pcm, point model {b['point_total_pcm']:.0f} pcm, {b['sigma']:.1f} sigma -> FAIL")
print('after the fact, Doppler scaled to static:', R['5_balance']['pk_scaled_windows'], 'OpenMC', R['5_balance']['MC'])
# %% [markdown]
# ## Cause of the failure, found afterwards
# Doppler effect at the final temperatures. `k1` and `k1_p100` had not settled; `k1b` and `k1b_p100` are the repeats
# from a settled source. p2 = power-squared weighting (as planned), p1 = power weighting.
# %%
D = json.load(open('results_dop2.json'))
for k, v in D.items():
    ref, cal, w, n = k.split('|')
    if n == 'k1_Tfinal': print(f"reference {ref:4s} strength from {cal:9s} {w}: point {v['point']:.0f} pcm, static {v['static']:.0f} pcm, {v['z']:+.1f} errors")
