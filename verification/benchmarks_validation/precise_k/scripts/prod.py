"""Production k runs: for each case, len(SEEDS) independent eigenvalue runs
with 1e6 particles/batch; inactive/active batches per seed from plan.json
(written after the pilot). Each run lives in runs/<case>/s<i>/.
Usage: CASES="godiva jezebel" python prod.py"""
import json
import os
import time

import pk_common as P

plan = json.load(open(os.path.join(P.WORK, 'plan.json')))
cases = os.environ.get('CASES', ' '.join(plan)).split()
for case in cases:
    p = plan[case]
    for i, seed in enumerate(P.SEEDS[:p['n_seeds']]):
        d = os.path.join(P.WORK, 'runs', case, f's{i}')
        nb = p['inactive'] + p['active']
        sp = P.setup(case, d, p['particles'], p['inactive'], nb, seed)
        if os.path.exists(sp):
            continue
        t0 = time.time()
        wall = P.run(d)
        json.dump({'seed': seed, 'wall_s': wall, 'particles': p['particles'],
                   'inactive': p['inactive'], 'batches': nb},
                  open(os.path.join(d, 'run.json'), 'w'))
        print(time.strftime('%H:%M:%S'), case, i, seed, f'{wall:.0f} s',
              flush=True)
