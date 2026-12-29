"""Replica-level tests of the COMSOL-coupled runs (ACCEPTANCE_D_COMSOL.md)."""
import json
import os
import sys

import numpy as np
from scipy import stats

D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, D)
sys.path.insert(0, os.path.join(D, 'taskF'))
import d_feedback as d
import f_feedback_check as f
from openmc.lib.dynamic import DynamicResults

eg = json.load(open(os.path.join(D, 'eigen.json')))
LABEL = os.environ.get('LABEL', 'comsol')
T = d.TIMES
y_fb, P, J = f.ref_with_cov(T, eg)                    # lagged PK + FD thermal
y_nofb = f.reference(T, eg, alpha=0.0)
band_rel = float(np.sqrt(np.sum((J / y_fb).mean(1)**2)))
out = {'label': LABEL, 'acceptance': json.load(open(os.path.join(D, 'acceptance_D_comsol_stamp.json')))}


def load(name):
    return DynamicResults.from_hdf5(os.path.join(D, f'tr_{name}', 'dynamic.h5'))


def offset(X, y):
    o = (X / y - 1).mean(1)
    return float(o.mean()), float(o.std(ddof=1) / np.sqrt(len(o))), o


def tf_end(name):
    log = json.load(open(os.path.join(D, f'tr_{name}', 'coupling_log.json')))
    adv = [e for e in log if 'step' in e]
    R = 1 + max(e['replica'] for e in adv)
    Tf = np.array([[e['Tf'] for e in adv if e['replica'] == k] for k in range(R)])
    w = [e['solver_wall_s'] for e in adv]
    return Tf[:, -1], (float(np.median(w)), float(np.max(w)), len(w))


# 1. null
X = load(f'null_{LABEL}')['neutron_density']
m, s, _ = offset(X, np.ones(X.shape[1]))
out['null'] = {'offset': [m, s], 't': m / s, 'pass': bool(abs(m / s) < 3)}
# 2. feedback vs PK + thermal (lagged)
Xf = load(f'fb_{LABEL}')['neutron_density']
m, s, of_c = offset(Xf, y_fb)
tfe, walls = tf_end(f'fb_{LABEL}')
pk_T = f.pf.run(T, eg['rho_ext'], eg['alpha_D'],
                [b for b, l in zip(eg['beta_i'], eg['lambda_i']) if b > 0 and l > 1e-6],
                [l for b, l in zip(eg['beta_i'], eg['lambda_i']) if b > 0 and l > 1e-6],
                eg['Lambda_dyn'], d.Q0, lagged=True, rhocp_scale=d.RHOCP_SCALE)['T_end'][-1]
zT = (tfe.mean() - pk_T) / (tfe.std(ddof=1) / np.sqrt(len(tfe)))
out['fb'] = {'offset': [m, s], 'pk_band_rel': band_rel,
             'z': m / np.hypot(s, band_rel), 'Tf_end': [float(tfe.mean()),
             float(tfe.std(ddof=1) / np.sqrt(len(tfe)))], 'Tf_end_pk': float(pk_T),
             'z_Tf': float(zT), 'n_end': [float(Xf[:, -1].mean()),
             float(Xf[:, -1].std(ddof=1) / np.sqrt(len(Xf)))], 'n_end_pk': float(y_fb[-1]),
             'exchange_wall_s_median_max_n': walls,
             'pass': bool(abs(m / np.hypot(s, band_rel)) < 3 and abs(zT) < 3)}
# 3. feedback off vs uncoupled, bitwise
A = load(f'nofb_{LABEL}')
U = load('uncoupled')
ex = [j for j, c in enumerate(A.columns)
      if c not in ('wall_time', 'fission_rate', 'nu_fission_rate', 'neutron_density')]
k = min(len(A.data), len(U.data))
out['nofb_vs_uncoupled'] = {'replicas': int(k), 'exact_columns_bitwise_equal':
                            bool(np.array_equal(A.data[:k][..., ex], U.data[:k][..., ex]))}
mo, so, _ = offset(A['neutron_density'], y_nofb)
out['nofb_vs_pk'] = {'offset': [mo, so], 't': mo / so}
# 4. COMSOL vs FD (feedback on), statistical
Xd = load('fb_fd')['neutron_density']
_, _, of_d = offset(Xd, y_fb)
dm = of_c.mean() - of_d.mean()
ds = np.hypot(of_c.std(ddof=1) / np.sqrt(len(of_c)), of_d.std(ddof=1) / np.sqrt(len(of_d)))
out['comsol_vs_fd_fb'] = {'offset_diff': [float(dm), float(ds)], 't': float(dm / ds),
                          'pass': bool(abs(dm / ds) < 3)}
tfd, _ = tf_end('fb_fd')
out['comsol_vs_fd_fb']['Tf_end_diff'] = [float(tfe.mean() - tfd.mean()), float(np.hypot(
    tfe.std(ddof=1) / np.sqrt(len(tfe)), tfd.std(ddof=1) / np.sqrt(len(tfd))))]
json.dump(out, open(os.path.join(D, f'results_D_{LABEL}_replica.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
