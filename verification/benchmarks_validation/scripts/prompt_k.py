"""Diagnostic for step 3: prompt multiplication k_p from an eigenvalue run with
delayed neutrons switched off (Settings.create_delayed_neutrons = False).
beta_eff(prompt method) = 1 - k_p/k0, and the one-point prompt decay
constant alpha_p = (k_p/k0 - 1)/l at delayed critical (nu/k0) — independent of
the IFP beta_eff. Usage: python prompt_k.py   (reads rossi/<case>/summary.json)"""
import json
import os
import subprocess
import sys

import numpy as np
import openmc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rossi_alpha as R

THREADS = int(os.environ.get('OMP_NUM_THREADS', '12'))
out = {}
for case in R.CASES:
    root = os.path.join(R.WORK, case)
    d = os.path.join(root, 'eigen_prompt')
    sp = os.path.join(d, 'statepoint.250.h5')
    if not os.path.exists(sp):
        os.makedirs(d, exist_ok=True)
        m = R.load(case)
        s = m.settings
        s.run_mode = 'eigenvalue'
        s.particles, s.inactive, s.batches = 50000, 50, 250
        s.create_delayed_neutrons = False
        s.output = {'tallies': False}
        m.export_to_model_xml(os.path.join(d, 'model.xml'))
        with open(os.path.join(d, 'out.txt'), 'w') as fh:
            subprocess.run(['openmc', '-s', str(THREADS)], cwd=d, check=True,
                           stdout=fh, stderr=subprocess.STDOUT)
    with openmc.StatePoint(sp) as f:
        kp = f.keff
    s = json.load(open(os.path.join(root, 'summary.json')))
    k0, sk0 = s['k0']
    ell = s['ell'][0]
    b = 1 - kp.n / k0
    sb = np.hypot(kp.s / k0, kp.n * sk0 / k0 ** 2)
    a = -b / ell
    out[case] = {'k_p': [kp.n, kp.s], 'k0': [k0, sk0],
                 'beta_eff_prompt_method': [b, sb],
                 'beta_eff_ifp': s['beta_eff'],
                 'alpha_dc_prompt_method': [a, abs(a) * sb / b],
                 'alpha_dc_ifp': s['alpha_ifp_dc'],
                 'alpha_dc_dyn': s['pulse_dc']['alpha_dyn'],
                 'alpha_measured': s['alpha_measured']}
    print(case, json.dumps(out[case]), flush=True)
json.dump(out, open(os.path.join(R.WORK, 'prompt_k_summary.json'), 'w'), indent=1)
