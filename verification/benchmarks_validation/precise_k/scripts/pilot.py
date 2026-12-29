"""Pilot runs: 1e6 particles/batch, 40 batches (25 inactive) from the
model's own starting source, Shannon entropy on a mesh. Gives the
per-history rate (for sizing the production runs) and the entropy trace
(for choosing the number of inactive batches). Writes precise_k/pilot.json."""
import json
import os

import numpy as np
import openmc

import pk_common as P

P_BATCH = 1_000_000
out = {}
for case in P.ALL if 'CASES' not in os.environ else os.environ['CASES'].split():
    d = os.path.join(P.WORK, 'pilot', case)
    sp = P.setup(case, d, P_BATCH, 25, 40, seed=31337)
    wall = P.run(d) if not os.path.exists(sp) else None
    with openmc.StatePoint(sp) as f:
        H = np.asarray(f.entropy)
        kg = np.asarray(f.k_generation)
        k = f.keff
    ina, act = P.rate_from_out(d)
    # batch after which entropy stays within the band of the last 15 batches
    tail = H[-15:]
    lo, hi = tail.mean() - 3 * tail.std(ddof=1), tail.mean() + 3 * tail.std(ddof=1)
    inside = (H >= lo) & (H <= hi)
    conv = int(len(H) - np.argmin(inside[::-1]))  if not inside.all() else 0
    out[case] = dict(entropy=H.tolist(), k_generation=kg.tolist(),
                     k=[k.n, k.s], rate_inactive=ina, rate_active=act,
                     wall_s=wall, entropy_converged_after=conv)
    print(case, 'k', k, 'rate', ina, act, 'H conv after', conv, flush=True)
    json.dump(out, open(os.path.join(P.WORK, 'pilot.json'), 'w'), indent=1)
