"""Precise static states of the 2D C5G7 core: k0, rod / moderator worths,
prompt-only k (beta_eff), 1/v absorber (generation time), large initial
condition. usage: refs_static.py [2d|3d]"""
import json, sys
import numpy as np
import td_run as T
A = 600.0
def run(three_d):
    pre = '3d_' if three_d else '2d_'; kw = dict(three_d=three_d)
    n = 400000; f = 1 if not three_d else 0.5
    st = {'ic': dict(particles=1000000, batches=100, inactive=60, ic=1000000, seed=77),
          'k0': dict(batches=int(60 + 2000 * f)), 'prompt': dict(prompt_only=True), 'alpha': dict(alpha=A)}
    if three_d:
        H = 128.52
        for q in (6, 3): st[f'rod_1_{q}'] = dict(rod_z={1: H - H / q})
    else:
        for r in (0.01, 0.05, 0.10): st[f'rod_{r}'] = dict(rod0=r, banks=[1])
        for m in (0.95, 0.90, 0.80): st[f'mod_{m}'] = dict(mod_nominal=m)
    out = {}
    for k, a in st.items():
        a = dict(dict(particles=n, batches=60 + 500, inactive=60, tallies=(k == 'ic')), **a, **kw)
        q = T.summary(T.static('static_' + pre + k, **a)); out[k] = {x: np.asarray(y).tolist() for x, y in q.items() if x in ('k', 'F0_per_n')}
        print(k, out[k], flush=True)
        json.dump(out, open(f'{T.HERE}/static_{pre[:2]}.json', 'w'), indent=1)
if __name__ == '__main__':
    run(sys.argv[1] == '3d')
