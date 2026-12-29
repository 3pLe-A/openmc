import json, os, numpy as np, core
from fc_prod import go
H = os.path.dirname(os.path.abspath(__file__)); T0 = np.load(H + '/T0.npy'); o = {}
for nm, T, sd in (('k1b', T0, 41), ('k1b_p100', T0 + 100., 42)):
    r = go(nm, T, (core.Z0, core.Z1), particles=200000, batches=540, inactive=40, src=H + '/eig/k1/statepoint.1240.h5', seed=sd); o[nm] = np.asarray(r['k'], float).tolist(); json.dump(o, open(H + '/confirm_k1.json', 'w'), indent=1); print(nm, o[nm], flush=True)
