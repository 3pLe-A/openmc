# %% [markdown]
# # Pre-release test G: COMSOL-coupled null transient, 64 replicas
#
# Settles the marginal 8-replica COMSOL null result (−1.79 ± 0.64 %) with
# the acceptance test in `ACCEPTANCE_G.md` (written and stamped before the
# run). The COMSOL thermal server is started separately with `thermal_server.py`.
#
# **User steps:** `python g_null_comsol.py model`, start the thermal server
# (`thermal_server.py <xch> comsol`), `python g_null_comsol.py child <xch>`,
# then `python g_null_comsol.py analyze`.

# %%
import json
import os
import subprocess
import sys

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) if '__file__' in dir() \
    else os.getcwd()
D = os.path.dirname(HERE)
sys.path.insert(0, D)
import d_feedback as d
import pk_feedback as pf

R, SEED = 64, 7001
WD = os.path.join(HERE, 'null_comsol64')


def model():
    eg = json.load(open(os.path.join(D, 'eigen.json')))
    os.makedirs(WD, exist_ok=True)
    m = d.transient_model(eg, R)
    m.settings.seed = SEED
    m.export_to_model_xml(os.path.join(WD, 'model.xml'))


def child(xdir):
    eg = json.load(open(os.path.join(D, 'eigen.json')))
    r = subprocess.run([sys.executable, os.path.join(D, 'd_feedback.py'), 'child',
                        'null_comsol64', xdir, str(eg['ppm1']), str(eg['F0_per_n']),
                        '1', '1'], cwd=WD,
                       stdout=open(os.path.join(WD, 'out.txt'), 'w'),
                       stderr=subprocess.STDOUT)
    sys.exit(r.returncode)


def reference(times, eg, drho):
    gi = [i for i, (b, l) in enumerate(zip(eg['beta_i'], eg['lambda_i']))
          if b > 0 and l > 1e-6]
    return pf.run(times, drho, 0.0, [eg['beta_i'][i] for i in gi],
                  [eg['lambda_i'][i] for i in gi], eg['Lambda_dyn'], d.Q0,
                  lagged=True, rhocp_scale=d.RHOCP_SCALE, feedback=False)['n_avg']


def tests(X, y, J):
    Rr, K = X.shape
    Dr = (X / y - 1).mean(1)
    sem = float(Dr.std(ddof=1) / np.sqrt(Rr))
    s_ref = float(np.abs((J / y).mean()))
    z = float(Dr.mean() / np.hypot(sem, s_ref))
    out = {'R': int(Rr), 'offset': [float(Dr.mean()), sem], 's_ref': s_ref,
           'z_offset': z, 'p_offset': float(2 * stats.norm.sf(abs(z))),
           'z_offset_mc_only': float(Dr.mean() / sem)}
    if Rr - K > 0:
        S = np.cov(X, rowvar=False) / Rr + np.outer(J, J)
        dd = X.mean(0) - y
        T2 = float(dd @ np.linalg.inv(S) @ dd)
        F = (Rr - K) / (K * (Rr - 1)) * T2
        out.update({'T2': T2, 'p_hotelling': float(stats.f.sf(F, K, Rr - K))})
    return out


def analyze():
    from openmc.lib.dynamic import DynamicResults
    eg = json.load(open(os.path.join(D, 'eigen.json')))
    T_comsol = json.load(open(os.path.join(D, 'verify_thermal_comsol.json')))['steady']['Tf_avg']
    dT = T_comsol - eg['Tf0']
    drho = eg['alpha_D'] * dT
    s_rho = eg['k0'][1] / eg['k0'][0]          # IC normalization uncertainty
    y = reference(d.TIMES, eg, drho)
    J = (reference(d.TIMES, eg, drho + s_rho) - reference(d.TIMES, eg, drho - s_rho)) / 2
    X = DynamicResults.from_hdf5(os.path.join(WD, 'dynamic.h5'))['neutron_density']
    X8 = DynamicResults.from_hdf5(os.path.join(D, 'tr_null_comsol', 'dynamic.h5'))['neutron_density']
    rep = {'acceptance': json.load(open(os.path.join(HERE, 'acceptance_stamp.json'))),
           'dT_initial_K': dT, 'drho_pred': drho, 'drho_over_beta': drho / eg['beta_eff'],
           'pred_offset_mean': float(np.mean(y - 1)), 's_rho_k0': s_rho,
           'G64': tests(X, y, J), 'first8_info': tests(X8, y, J),
           'pooled72_info': tests(np.vstack([X, X8]), y, J)}
    g = rep['G64']
    rep['pass_offset'] = bool(g['p_offset'] >= 0.005)
    rep['pass_hotelling'] = bool(g.get('p_hotelling', 0) >= 0.005)
    log = json.load(open(os.path.join(WD, 'coupling_log.json')))
    w = [e['solver_wall_s'] for e in log if 'step' in e]
    rep['exchange_wall_s'] = [float(np.median(w)), float(np.max(w)), len(w)]
    json.dump(rep, open(os.path.join(HERE, 'results_G.json'), 'w'), indent=1)
    print(json.dumps(rep, indent=1))


if __name__ == '__main__' and len(sys.argv) > 1 and 'ipykernel' not in sys.modules:
    {'model': model, 'analyze': analyze}.get(sys.argv[1], lambda: child(sys.argv[2]))()
