import json, numpy as np, td_run as T
o = {}
for sd in (9101, 9102, 9103):
    q = T.summary(T.static(f'static_confirm_3d_k0_{sd}', particles=400000, inactive=60, batches=460, seed=sd, three_d=True)); o[str(sd)] = np.asarray(q['k']).tolist(); print(sd, o[str(sd)], flush=True); json.dump(o, open('confirm_k0.json', 'w'), indent=1)
