# %% [markdown]
# # Pre-release test F: decisive rerun of the feedback case
#
# 64 replicas of D's feedback transient (FD thermal stand-in as a separate
# process), new seeds, tested against point kinetics + the same thermal
# model with the same one-step coupling lag, using the acceptance test in
# `ACCEPTANCE_F.md` (written and stamped before the run).
#
# **User steps:** run from `$OPENMC_TD_ROOT/prerelease/feedback/taskF` with the
# `openmc-td` env; `python f_feedback_check.py run main` (and `run half`),
# then `python f_feedback_check.py analyze`. ~1.5-2 h per run on 24 threads.

# %%
import json
import os
import subprocess
import sys
import time

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) if '__file__' in dir() \
    else os.getcwd()
DDIR = os.path.dirname(HERE)
sys.path.insert(0, DDIR)
import d_feedback as d          # model, child driver, constants of test D
import pk_feedback as pf

RUNS = {'main': dict(seed=6007, R=64, half=False),
        'half': dict(seed=6011, R=64, half=True)}
WINDOW = (3.0e-3, 19.0e-3)


def grid(half):
    t = d.TIMES
    if not half:
        return t
    return np.unique(np.concatenate([t, 0.5 * (t[1:] + t[:-1])]))


def stamp(stage, event, **kw):
    tl_path = os.path.join(HERE, 'timeline.json')
    tl = json.load(open(tl_path)) if os.path.exists(tl_path) else []
    from datetime import datetime, timezone
    tl.append(dict(stage=stage, event=event, utc=datetime.now(
        timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), **kw))
    json.dump(tl, open(tl_path, 'w'), indent=1)


# %% [markdown]
# ## Run (thermal server started in its own process and env)

# %%
def run(name):
    c = RUNS[name]
    wd = os.path.join(HERE, name)
    if os.path.exists(os.path.join(wd, 'dynamic.h5')):
        return
    os.makedirs(wd, exist_ok=True)
    eg = json.load(open(os.path.join(DDIR, 'eigen.json')))
    m = d.transient_model(eg, c['R'])
    m.settings.seed = c['seed']
    m.settings.dynamic = dict(m.settings.dynamic, times=grid(c['half']))
    m.export_to_model_xml(os.path.join(wd, 'model.xml'))
    xdir = os.path.join(wd, 'xch')
    os.makedirs(xdir, exist_ok=True)
    srv = subprocess.Popen(
        ['bash', '-c', 'source $(conda info --base)/etc/profile.d/conda.sh && conda '
         f'activate comsol-mph && cd {DDIR} && OMP_NUM_THREADS=1 exec python '
         f'thermal_server.py {xdir} fd'],
        stdout=open(os.path.join(wd, 'server.log'), 'w'), stderr=subprocess.STDOUT)
    stamp(name, 'start', **c)
    t = time.time()
    r = subprocess.run([sys.executable, os.path.join(DDIR, 'd_feedback.py'),
                        'child', f'fb_{name}', xdir, str(eg['ppm1']),
                        str(eg['F0_per_n']), '1', '1'], cwd=wd,
                       stdout=open(os.path.join(wd, 'out.txt'), 'w'),
                       stderr=subprocess.STDOUT)
    stamp(name, 'end', wall_s=time.time() - t, returncode=r.returncode)
    import exchange
    try:
        exchange.Client(xdir, timeout=30).request('quit')
    except Exception:
        srv.terminate()
    srv.wait(timeout=60)


# %% [markdown]
# ## Reference and pre-registered tests

# %%
def reference(times, eg, rho=None, alpha=None, bscale=1.0, Lam=None, lagged=True):
    gi = [i for i, (b, l) in enumerate(zip(eg['beta_i'], eg['lambda_i']))
          if b > 0 and l > 1e-6]
    b = np.array([eg['beta_i'][i] for i in gi]) * bscale
    l = [eg['lambda_i'][i] for i in gi]
    return pf.run(times, eg['rho_ext'] if rho is None else rho,
                  eg['alpha_D'] if alpha is None else alpha, b, l,
                  Lam or eg['Lambda_dyn'], d.Q0, lagged=lagged, h=2e-5,
                  rhocp_scale=d.RHOCP_SCALE)['n_avg']


def ref_with_cov(times, eg):
    y = reference(times, eg)
    J = []
    for key, s in (('rho', eg['rho_ext_std']), ('alpha', eg['alpha_D_std']),
                   ('bscale', eg['beta_eff_std'] / eg['beta_eff']),
                   ('Lam', eg['Lambda_dyn_std'])):
        if key == 'Lam':
            f = lambda h: reference(times, eg, Lam=eg['Lambda_dyn'] + h)
        elif key == 'bscale':
            f = lambda h: reference(times, eg, bscale=1 + h)
        elif key == 'rho':
            f = lambda h: reference(times, eg, rho=eg['rho_ext'] + h)
        else:
            f = lambda h: reference(times, eg, alpha=eg['alpha_D'] + h)
        J.append((f(s) - f(-s)) / 2)
    J = np.array(J)
    return y, J.T @ J, J


def analyze():
    from openmc.lib.dynamic import DynamicResults
    eg = json.load(open(os.path.join(DDIR, 'eigen.json')))
    rep = {'acceptance': json.load(open(os.path.join(HERE, 'acceptance_stamp.json'))),
           'runs': {}}
    for name, c in RUNS.items():
        f = os.path.join(HERE, name, 'dynamic.h5')
        if not os.path.exists(f):
            continue
        X = DynamicResults.from_hdf5(f)['neutron_density']
        R, K = X.shape
        tt = grid(c['half'])
        tm = 0.5 * (tt[1:] + tt[:-1])
        y, P, J = ref_with_cov(tt, eg)
        y_cont = reference(tt, eg, lagged=False)
        m = X.mean(0)
        S = np.cov(X, rowvar=False) / R
        # 1. window test
        w = (tm >= WINDOW[0]) & (tm <= WINDOW[1])
        D = (X[:, w] / y[w] - 1).mean(1)
        sP = float(np.sqrt(np.sum(((J[:, w] / y[w]).mean(1))**2)))
        semD = float(D.std(ddof=1) / np.sqrt(R))
        zW = float(D.mean() / np.hypot(semD, sP))
        pW = float(2 * stats.norm.sf(abs(zW)))
        # 2. whole transient, Hotelling with full covariance
        dlt = m - y
        Ci = np.linalg.inv(S + P)
        T2 = float(dlt @ Ci @ dlt)
        if R - K > 0:
            Fs = (R - K) / (K * (R - 1)) * T2
            pH = float(stats.f.sf(Fs, K, R - K))
        else:
            Fs, pH = None, None
        one = np.ones(K)
        zbar = float(one @ Ci @ dlt / np.sqrt(one @ Ci @ one))
        # information
        sd = np.sqrt(np.diag(S))
        rep['runs'][name] = {
            **c, 'R': int(R), 'K': int(K), 'window_steps': int(w.sum()),
            'window_offset': [float(D.mean()), semD], 'window_pk_shift': sP,
            'z_window': zW, 'p_window': pW, 'pass_window': bool(pW >= 0.005),
            'T2': T2, 'F': Fs, 'p_hotelling': pH, 'z_mean_gls': zbar,
            'pass_whole': bool(pH is not None and pH >= 0.005),
            't_mid': tm.tolist(), 'n_mc': m.tolist(), 'n_std': sd.tolist(),
            'pk_lagged': y.tolist(), 'pk_continuous': y_cont.tolist(),
            'z_diag': ((m - y) / np.sqrt(np.diag(S + P))).tolist(),
            'lag_effect_max_rel': float(np.max(np.abs(y / y_cont - 1))),
            'whole_offset': [float(((X / y - 1).mean(1)).mean()),
                             float(((X / y - 1).mean(1)).std(ddof=1) / np.sqrt(R))]}
    if 'main' in rep['runs'] and 'half' in rep['runs']:
        A = DynamicResults.from_hdf5(os.path.join(HERE, 'main', 'dynamic.h5'))['neutron_density']
        B = DynamicResults.from_hdf5(os.path.join(HERE, 'half', 'dynamic.h5'))['neutron_density']
        B2 = 0.5 * (B[:, 0::2] + B[:, 1::2])  # equal sub-steps -> main grid averages
        Sd = np.cov(A, rowvar=False) / len(A) + np.cov(B2, rowvar=False) / len(B2)
        dd = A.mean(0) - B2.mean(0)
        T2 = float(dd @ np.linalg.inv(Sd) @ dd)
        Rm, K = min(len(A), len(B2)), A.shape[1]
        rep['main_vs_half'] = {'T2': T2, 'p_hotelling': float(stats.f.sf(
            (Rm - K) / (K * (Rm - 1)) * T2, K, Rm - K)),
            'max_abs_rel_diff': float(np.max(np.abs(dd / A.mean(0))))}
    json.dump(rep, open(os.path.join(HERE, 'results_F.json'), 'w'), indent=1)
    plot(rep)
    return rep


def plot(rep):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    runs = list(rep['runs'])
    fig, ax = plt.subplots(2, len(runs), figsize=(6.5 * len(runs), 7), squeeze=False)
    for j, name in enumerate(runs):
        r = rep['runs'][name]
        t = np.array(r['t_mid']) * 1e3
        m, s = np.array(r['n_mc']), np.array(r['n_std'])
        y, yc = np.array(r['pk_lagged']), np.array(r['pk_continuous'])
        ax[0, j].plot(t, y, 'k-', label='PK + thermal, lagged as MC')
        ax[0, j].plot(t, yc, 'k:', label='PK + thermal, continuous')
        ax[0, j].errorbar(t, m, yerr=2 * s, fmt='o', ms=3, label=f'MC ±2σ (R={r["R"]})')
        ax[0, j].axvspan(WINDOW[0] * 1e3, WINDOW[1] * 1e3, color='0.93')
        ax[0, j].legend(fontsize=7)
        ax[0, j].set_title(f"{name}: window z = {r['z_window']:+.2f} (p {r['p_window']:.3f}); "
                           f"Hotelling p {r['p_hotelling']:.3f}", fontsize=9)
        ax[1, j].plot(t, (m / y - 1) * 100, 'o-', ms=3)
        ax[1, j].fill_between(t, -200 * s / y, 200 * s / y, color='0.85')
        ax[1, j].axhline(0, color='k', lw=0.5)
        ax[1, j].set_xlabel('time [ms]')
        ax[1, j].set_ylabel('(MC − PK_lagged)/PK [%], band ±2σ')
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'F_feedback_check.png'), dpi=130)


if __name__ == '__main__' and len(sys.argv) > 1 and 'ipykernel' not in sys.modules:
    os.chdir(HERE)
    if sys.argv[1] == 'run':
        for n in sys.argv[2:]:
            run(n)
    elif sys.argv[1] == 'analyze':
        analyze()
