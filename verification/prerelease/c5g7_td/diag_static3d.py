"""Independent repeat of the 3D k0 (new seed, twice the active batches) and worth at more depths."""
import json, numpy as np, td_run as T
H = 128.52; o = {}
for n, a in {'k0b': dict(batches=2060, seed=9001), 'rod_1_12': dict(rod_z={1: H - H/12}, batches=560, seed=9002), 'rod_1_4': dict(rod_z={1: H - H/4}, batches=560, seed=9003)}.items():
    q = T.summary(T.static('static_diag_3d_' + n, particles=400000, inactive=60, three_d=True, **a)); o[n] = np.asarray(q['k']).tolist(); print(n, o[n], flush=True); json.dump(o, open('diag_static3d.json', 'w'), indent=1)
