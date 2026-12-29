# %% [markdown]
# # Pre-release test H: C5G7-TD benchmark
#
# Dynamic OpenMC against published nTRACER curves and point kinetics (2D: TD0-1, TD1-1, TD2-1,
# TD3-4; 3D: TD4-1). The specification data and the digitised curves are not included; `README.md` in this
# folder says where the specification is printed and how to make the data file.
#
# **User steps**
# 1. Start Jupyter in `$OPENMC_TD_ROOT/prerelease/c5g7_td`, kernel `openmc-td`.
# 2. To look at results, run the cells below (seconds).
# 3. To repeat the runs (about a day): `python refs_static.py 2d`, `python td2d.py run TD0-1 200 2000 REPS JOBS`
#    (likewise the others); 3D: `python refs_static.py 3d`, `python td2d.py run TD4-1 200 2000 2 120`. Finished jobs are skipped.
#
# **Expected:** null = 1; the four 2D cases within 2 % of nTRACER. The first TD4-1 run is about 3 % high after
# 3 s and **fails** there, because its k0 was 10 pcm too low. The second run (k0 from five seeds, settled start, 2000 instead of 200 neutrons,
# stricter limit fixed beforehand) is within 1 % and passes. To repeat it: `python td3d_rerun.py ic`,
# `python td3d_rerun.py null 120`, `python td3d_rerun.py td4 120` (about 18 h), `python analyze_rerun.py`.
# %%
import json
import matplotlib.pyplot as plt
R = json.load(open('results_H.json')); R4 = json.load(open('results_TD4.json'))
# %% [markdown]
# ## 2D cases: OpenMC, point kinetics and nTRACER per window
# %%
for c in ('null', 'TD0-1', 'TD1-1', 'TD2-1', 'TD3-4'):
    for w in R[c]['windows']:
        print(c, w['t'], f"OpenMC {w['mc']:.4f} +- {w['err']:.4f}  PK {w['pk']:.4f}",
              f"nTRACER points {w['nTRACER']:.4f}, difference {w['diff']:+.4f}" if 'nTRACER' in w else '')
# %% [markdown]
# ## 3D case TD4-1
# %%
for w in R4['windows']:
    print(w['t'], f"OpenMC {w['mc_pts']:.4f}  nTRACER {w['nTRACER']:.4f}  diff {w['diff']:+.4f}  limit {w['limit']:.4f}", 'pass' if w['nT_ok'] else 'FAIL', f" MC/PK {w['mc_over_pk']:.3f}")
# %%
fig, ax = plt.subplots(2, 3, figsize=(15, 7))
for a, c in zip(ax.flat, ('null', 'TD0-1', 'TD1-1', 'TD2-1', 'TD3-4', 'TD4-1')):
    q = R4 if c == 'TD4-1' else R[c]
    a.errorbar(q['t'], q['F'], q['F_err'] if c == 'TD4-1' else q['err'], fmt='.', ms=3, label='OpenMC')
    a.plot(q['t'], q['pk'], 'k--', lw=1, label='point kinetics'); a.set_title(c); a.set_xlabel('time [s]')
ax[0, 0].legend(); fig.tight_layout()
# %% [markdown]
# ## Second run of the 3D cases
# k0 from five independent seeds; error from their scatter.
# %%
P = json.load(open('k0_pooled.json')); Q = json.load(open('results_rerun.json'))
print('k0 runs', [round(x[0], 6) for x in P['runs']], '| combined', round(P['k0'], 6), '+-', round(P['err'], 6), '| chi2', round(P['chi2'], 1), 'for', P['dof'])
for w in Q['null']['windows']: print('null', w['t'], f"{w['mean']:.3f} +- {w['se']:.3f} (replicas) +- {w['k0']:.3f} (k0)", w['verdict'])
for w in Q['TD4-1']['windows']: print('TD4-1', w['t'], f"to nTRACER {w['diff_pct']:+.1f} %, limit {w['limit_pct']:.1f} %, {w['sigma']:+.1f} errors", w['verdict'])
# %%
S = json.load(open('results_rerun_series.json')); fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for a, c in zip(ax, ('null', 'TD4-1')):
    a.errorbar(S['t'], S[c], S[c + '_err'], fmt='.', ms=3, label='OpenMC'); a.set_title(c + ', second run'); a.set_xlabel('time [s]')
ax[0].axhline(1, color='k', ls='--', lw=1); ax[1].plot(S['t'], S['pk'], 'k--', lw=1, label='point kinetics'); ax[1].legend(); fig.tight_layout()
