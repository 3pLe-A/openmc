"""Step 3 follow-up: precise k of each ICSBEP model (200 000 x 550 batches,
50 inactive, 1e8 active histories) so that the delayed-critical dynamic runs
(nu divided by the 1.25e7-history k0) can be compared with IFP without the
k0 statistical error dominating:
    alpha_pred(run) = ((k_true/k0_used)(1 - beta_eff) - 1)/l
Writes rossi/precise_k_summary.json."""
import json
import os
import subprocess
import sys

import numpy as np
import openmc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rossi_alpha as R

THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))
out = {}
for case in R.CASES:
    root = os.path.join(R.WORK, case)
    d = os.path.join(root, 'eigen_precise')
    sp = os.path.join(d, 'statepoint.550.h5')
    if not os.path.exists(sp):
        os.makedirs(d, exist_ok=True)
        m = R.load(case)
        s = m.settings
        s.run_mode = 'eigenvalue'
        s.particles, s.inactive, s.batches = 200000, 50, 550
        s.seed = 7919          # independent of the IFP run
        s.output = {'tallies': False}
        m.export_to_model_xml(os.path.join(d, 'model.xml'))
        with open(os.path.join(d, 'out.txt'), 'w') as fh:
            subprocess.run(['openmc', '-s', str(THREADS)], cwd=d, check=True,
                           stdout=fh, stderr=subprocess.STDOUT)
    with openmc.StatePoint(sp) as f:
        kt = f.keff
    s = json.load(open(os.path.join(root, 'summary.json')))
    k0 = s['k0'][0]
    b, sb = s['beta_eff']
    ell, sell = s['ell']
    r = kt.n / k0
    a = (r * (1 - b) - 1) / ell
    sa = np.sqrt((kt.s / k0 * (1 - b) / ell) ** 2 + (r * sb / ell) ** 2 + (a * sell / ell) ** 2)
    row = {'k_precise': [kt.n, kt.s], 'k0_used': k0,
           'alpha_pred_dc_run': [a, sa], 'alpha_ifp_dc_nominal': s['alpha_ifp_dc']}
    for suf in ('', '_r24'):
        f = os.path.join(root, f'summary{suf}.json')
        if os.path.exists(f):
            dd = json.load(open(f))['pulse_dc']['alpha_dyn']
            row[f'alpha_dyn_dc{suf}'] = dd
            row[f'z{suf}'] = (dd[0] - a) / np.hypot(dd[1], sa)
    out[case] = row
    print(case, json.dumps(row), flush=True)
json.dump(out, open(os.path.join(R.WORK, 'precise_k_summary.json'), 'w'), indent=1)
