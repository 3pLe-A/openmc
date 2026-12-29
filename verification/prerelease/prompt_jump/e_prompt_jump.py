# %% [markdown]
# # Pre-release test E: the prompt-jump region
#
# Recurring 1-2.5 sigma runs of dynamic MC vs point kinetics in the first
# milliseconds (V3, V4, B minus, D feedback). This test reruns the fresh CE
# pin cell of V4 with the precise k values (2.4 pcm), 64 replicas,
# N = 20000 and fine steps over 0-5 ms, and applies the acceptance test
# written down *before* the runs (`ACCEPTANCE.md`, timestamped in
# `acceptance_stamp.json`).
#
# **User steps:** activate `openmc-td`, run `python e_prompt_jump.py run
# <case>` for null, m50, p50, m50_half (and optionally m50_lowN), then
# `python e_prompt_jump.py analyze`. Each case takes ~30 min on 24 threads.
#
# **Expected:** if the method is unbiased and PK is adequate, all
# Hotelling tests pass (p >= 0.01) and |mean z| < 3.

# %%
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone

import numpy as np
import openmc

HERE = os.path.dirname(os.path.abspath(__file__)) if '__file__' in dir() \
    else os.getcwd()
PRE = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(PRE, 'depletion_to_transient'))
import b_depl_transient as b          # V4 pin-cell model (same materials)
sys.path.insert(0, os.path.expandvars('$OPENMC_TD_ROOT/basic'))
import pk

THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))
V4 = os.path.expandvars('$OPENMC_TD_ROOT/basic/v4_ce_pincell')
IC = os.path.join(V4, 'eigen_ic', 'initial_condition.h5')
K0 = (1.2312537867371058, 2.3788148397205267e-05)
K1 = {'null': K0, 'm50': (1.2367032160175684, 2.4225740448070763e-05),
      'p50': (1.2258521, 2.4e-05)}
PPM = {'null': 1000.0, 'm50': 950.0, 'p50': 1050.0}
CASES = {
    'null': dict(state='null', dt=0.25e-3, N=20000, R=64, seed=1009),
    'm50': dict(state='m50', dt=0.25e-3, N=20000, R=64, seed=2003),
    'p50': dict(state='p50', dt=0.25e-3, N=20000, R=64, seed=3001),
    'm50_half': dict(state='m50', dt=0.125e-3, N=20000, R=64, seed=4001),
    'm50_lowN': dict(state='m50', dt=0.25e-3, N=5000, R=256, seed=5003),
}
T_END = 5.0e-3
TL = os.path.join(HERE, 'timeline.json')


def stamp(stage, event, **kw):
    tl = json.load(open(TL)) if os.path.exists(TL) else []
    tl.append(dict(stage=stage, event=event, utc=datetime.now(
        timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), **kw))
    json.dump(tl, open(TL, 'w'), indent=1)


def times(dt):
    return np.linspace(0.0, T_END, int(round(T_END / dt)) + 1)


# %% [markdown]
# ## Runs

# %%
def child(state):
    import openmc.lib
    openmc.lib.init(['-s', str(THREADS)])
    mat = openmc.lib.materials[3]

    def set_ppm(p):
        nucs = list(mat.nuclides)
        dens = list(mat.densities)
        for n, v in zip(*b.boron_densities(p)):
            dens[nucs.index(n)] = v
        mat.set_densities(nucs, dens)

    openmc.lib.run_dynamic(
        before_step=lambda s, t0, t1: set_ppm(PPM[state]) if s == 0 else None,
        before_replica=lambda r: set_ppm(1000.0))
    openmc.lib.finalize()


def run(case):
    c = CASES[case]
    d = os.path.join(HERE, case)
    if os.path.exists(os.path.join(d, 'dynamic.h5')):
        return
    os.makedirs(d, exist_ok=True)
    m = b.build_model(b.fresh_fuel())
    s = m.settings
    s.run_mode = 'fixed source'
    s.particles = c['N']
    s.batches = c['R']
    s.seed = c['seed']
    s.dynamic = {'times': times(c['dt']), 'particles': c['N'],
                 'precursors': c['N'], 'initial_condition': IC,
                 'keff': K0[0]}
    m.export_to_model_xml(os.path.join(d, 'model.xml'))
    stamp(case, 'start', **c)
    t = time.time()
    r = subprocess.run([sys.executable, os.path.abspath(__file__), 'child',
                        c['state']], cwd=d,
                       stdout=open(os.path.join(d, 'out.txt'), 'w'),
                       stderr=subprocess.STDOUT)
    stamp(case, 'end', wall_s=time.time() - t, returncode=r.returncode)


# %% [markdown]
# ## Point-kinetics reference and its parameter covariance

# %%
def v4_kinetics():
    import glob
    sp = openmc.StatePoint(os.path.join(V4, 'eigen_ic', 'statepoint.150.h5'))
    t = sp.get_tally(name='ifp')
    v = lambda sc, val='mean': t.get_values(scores=[sc], value=val).ravel()[0]
    nt, nb, de = v('ifp-time-numerator'), v('ifp-beta-numerator'), v('ifp-denominator')
    snt, snb, sde = (v(x, 'std_dev') for x in ('ifp-time-numerator',
                                               'ifp-beta-numerator',
                                               'ifp-denominator'))
    s = json.load(open(os.path.join(V4, 'summary.json')))
    beta = nb / de
    return {'beta_i': np.array(s['beta_i']), 'lambda_i': np.array(s['lambda_i']),
            'beta': beta, 'sbeta': beta * np.hypot(snb / nb, sde / de),
            'Lambda': nt / de, 'sLambda': nt / de * np.hypot(snt / nt, sde / de)}


def rho_of(state):
    k1, s1 = K1[state]
    rho = 1 - K0[0] / k1
    srho = np.hypot(K0[1] / k1, K0[0] * s1 / k1**2) if state != 'null' else K0[1] / K0[0]
    return rho, srho


def pk_curve(tt, rho, kin, bscale=1.0, Lam=None):
    return pk.solve(tt, lambda s: rho, kin['beta_i'] * bscale, kin['lambda_i'],
                    Lam or kin['Lambda'])[1][:, 0]


def pk_with_cov(tt, state, kin):
    rho, srho = rho_of(state)
    y = pk_curve(tt, rho, kin)
    J = []
    for dth, f in ((srho, lambda h: pk_curve(tt, rho + h, kin)),
                   (kin['sbeta'] / kin['beta'], lambda h: pk_curve(tt, rho, kin, bscale=1 + h)),
                   (kin['sLambda'], lambda h: pk_curve(tt, rho, kin, Lam=kin['Lambda'] + h))):
        h = dth if dth > 0 else 1e-9
        J.append((f(h) - f(-h)) / 2)       # change for a 1-sigma shift
    J = np.array(J)
    return y, J.T @ J, rho, srho


# %% [markdown]
# ## Statistics (as pre-registered)

# %%
def hotelling(d, S, P, R):
    from scipy import stats
    K = len(d)
    C = S + P
    Ci = np.linalg.inv(C)
    T2 = float(d @ Ci @ d)
    F = (R - K) / (K * (R - 1)) * T2
    p = float(stats.f.sf(F, K, R - K))
    one = np.ones(K)
    zbar = float(one @ Ci @ d / np.sqrt(one @ Ci @ one))
    return T2, F, p, zbar


def load(case):
    from openmc.lib.dynamic import DynamicResults
    return DynamicResults.from_hdf5(os.path.join(HERE, case, 'dynamic.h5'))


def analyze():
    kin = v4_kinetics()
    rep = {'kinetics': {k: (v.tolist() if hasattr(v, 'tolist') else v)
                        for k, v in kin.items()}, 'cases': {}}
    for case, c in CASES.items():
        if not os.path.exists(os.path.join(HERE, case, 'dynamic.h5')):
            continue
        res = load(case)
        X = res['neutron_density']            # (R, K)
        R, K = X.shape
        tt = times(c['dt'])
        y, P, rho, srho = pk_with_cov(tt, c['state'], kin)
        if c['state'] == 'null':
            y = np.ones(K)
        m = X.mean(axis=0)
        S = np.cov(X, rowvar=False) / R
        d = m - y
        T2, F, p, zbar = hotelling(d, S, P, R)
        _, _, _, zbar_rel = hotelling(d / y, S / np.outer(y, y), P / np.outer(y, y), R)
        sd = np.sqrt(np.diag(S))
        zdiag = d / np.sqrt(np.diag(S + P))
        rep['cases'][case] = {
            **c, 'R': int(R), 'K': int(K), 'rho': rho, 'rho_std': srho,
            'rho_over_beta': rho / kin['beta'],
            't_mid': (0.5 * (tt[1:] + tt[:-1])).tolist(), 'n_mc': m.tolist(),
            'n_std': sd.tolist(), 'rel_std': (sd / m).tolist(), 'pk': y.tolist(),
            'pk_std': np.sqrt(np.diag(P)).tolist(),
            'T2': T2, 'F': F, 'p_hotelling': p, 'z_mean_gls': zbar,
            'z_mean_gls_rel': zbar_rel,
            'rms_z_diag': float(np.sqrt(np.mean(zdiag**2))),
            'mean_z_diag': float(np.mean(zdiag)), 'z_diag': zdiag.tolist(),
            'offset_rel_mean': float(np.mean(d / y)),
            'pass': bool(p >= 0.01 and abs(zbar) < 3),
            # supplementary (not pre-registered): per-replica mean relative
            # offset over the window, t with R-1 dof; PK parameter
            # uncertainty added as a common relative shift
            'supp_offset_rel': [float(((X / y - 1).mean(1)).mean()),
                                float(((X / y - 1).mean(1)).std(ddof=1) / np.sqrt(R))],
            'supp_pk_rel_shift': float(np.mean(np.sqrt(np.diag(P)) / y)),
            'wall_s_per_replica': float(res['wall_time'].sum(axis=1).mean())}
    for c in rep['cases'].values():
        o, so = c['supp_offset_rel']
        c['supp_t_offset'] = o / so
        c['supp_z_offset_incl_pk'] = o / np.hypot(so, c['supp_pk_rel_shift'])
    # 5. step size / combing: m50 vs m50_half (and m50_lowN) on the 0.25 ms grid
    if 'm50' in rep['cases']:
        A = load('m50')['neutron_density']
        for other in ('m50_half', 'm50_lowN'):
            if other not in rep['cases']:
                continue
            B_ = load(other)['neutron_density']
            if B_.shape[1] == 2 * A.shape[1]:
                B_ = 0.5 * (B_[:, 0::2] + B_[:, 1::2])   # step averages, equal widths
            Ra, Rb = len(A), len(B_)
            S = np.cov(A, rowvar=False) / Ra + np.cov(B_, rowvar=False) / Rb
            d = A.mean(0) - B_.mean(0)
            Reff = min(Ra, Rb)
            T2, F, p, zbar = hotelling(d, S, np.zeros_like(S), Reff)
            rep[f'm50_vs_{other}'] = {'T2': T2, 'p_hotelling': p, 'z_mean': zbar,
                                     'max_abs_rel_diff': float(np.max(np.abs(d) / A.mean(0))),
                                     'pass': bool(p >= 0.01 and abs(zbar) < 3)}
    # 6. few-replica subsets (naive diagonal errors), m50
    if 'm50' in rep['cases']:
        X = load('m50')['neutron_density']
        y = np.array(rep['cases']['m50']['pk'])
        out = {}
        for n in (8, 10):
            rms, mean = [], []
            for j in range(len(X) // n):
                Y = X[j * n:(j + 1) * n]
                z = (Y.mean(0) - y) / (Y.std(0, ddof=1) / np.sqrt(n))
                rms.append(np.sqrt(np.mean(z**2)))
                mean.append(np.mean(z))
            rms, mean = np.array(rms), np.array(mean)
            out[n] = {'n_subsets': len(rms), 'rms_z': rms.tolist(), 'mean_z': mean.tolist(),
                      'frac_rms_ge_1.12': float(np.mean(rms >= 1.12)),
                      'frac_absmean_ge_0.81': float(np.mean(np.abs(mean) >= 0.81))}
        rep['few_replica_subsets_m50'] = out
    json.dump(rep, open(os.path.join(HERE, 'results_E.json'), 'w'), indent=1)
    plot(rep)
    return rep


def plot(rep):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cases = [c for c in ('null', 'm50', 'p50', 'm50_half', 'm50_lowN') if c in rep['cases']]
    fig, ax = plt.subplots(2, len(cases), figsize=(4.6 * len(cases), 7), squeeze=False)
    for j, case in enumerate(cases):
        c = rep['cases'][case]
        t = np.array(c['t_mid']) * 1e3
        m, s, y = np.array(c['n_mc']), np.array(c['n_std']), np.array(c['pk'])
        ax[0, j].plot(t, y, 'k-', label='PK' if case != 'null' else '1')
        ax[0, j].errorbar(t, m, yerr=2 * s, fmt='o', ms=3, label='MC ±2σ')
        ax[0, j].set_title(f"{case}: ρ = {c['rho_over_beta']:+.3f} β, R = {c['R']}, "
                           f"N = {c['N']}", fontsize=9)
        ax[0, j].legend(fontsize=7)
        ax[1, j].plot(t, (m - y) / y * 100, 'o-', ms=3)
        ax[1, j].fill_between(t, -2 * s / y * 100, 2 * s / y * 100, color='0.85')
        ax[1, j].axhline(0, color='k', lw=0.5)
        ax[1, j].set_title(f"p(T²) = {c['p_hotelling']:.3f}, z̄ = {c['z_mean_gls']:+.2f}",
                           fontsize=9)
        ax[1, j].set_xlabel('time [ms]')
        ax[1, j].set_ylabel('(MC − ref)/ref [%]  (band: ±2σ_MC)')
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'E_prompt_jump.png'), dpi=130)


if __name__ == '__main__' and len(sys.argv) > 1 and 'ipykernel' not in sys.modules:
    if sys.argv[1] == 'child':          # runs in its case directory
        child(sys.argv[2])
        sys.exit(0)
    os.chdir(HERE)
    if sys.argv[1] == 'run':
        for case in sys.argv[2:]:
            run(case)
    elif sys.argv[1] == 'analyze':
        analyze()
