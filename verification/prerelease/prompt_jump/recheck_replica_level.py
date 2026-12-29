"""Recompute the Rossi-alpha (precise-k, 24 replicas) and the stationarity
slopes from dynamic.h5 and compare with the stored summaries. Both were
already replica-level estimates; this confirms they reproduce."""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.expandvars('$OPENMC_SRC'))
from openmc.lib.dynamic import DynamicResults

BV = os.path.expandvars('$OPENMC_TD_ROOT/benchmarks_validation')
out = {'rossi': {}, 'stationarity': {}}
rs = json.load(open(f'{BV}/precise_k/rossi_precise_summary.json'))
for case, row in rs.items():
    res = DynamicResults.from_hdf5(f'{BV}/rossi/{case}/pulse_dc_pk24/dynamic.h5')
    nw = res['neutron_weight']
    te = res.times              # step ends (as in rossi_alpha.py)
    tau = row['tau_s']
    sel = (te >= 2 * tau) & (te <= 8 * tau)
    a = np.array([np.polyfit(te[sel], np.log(nw[r, sel]), 1)[0] for r in range(len(nw))])
    new = [a.mean(), a.std(ddof=1) / np.sqrt(len(a))]
    out['rossi'][case] = {'stored': row['alpha_dyn'], 'recomputed': new, 'R': len(a)}
    print(f"rossi {case:10s} stored {row['alpha_dyn'][0]:.5e} ± {row['alpha_dyn'][1]:.3e} | "
          f"recomputed {new[0]:.5e} ± {new[1]:.3e} (R={len(a)})")
for f in sorted(glob.glob(f'{BV}/stationarity*/**/summary.json', recursive=True)):
    s = json.load(open(f))
    d = os.path.join(os.path.dirname(f), 'stationary', 'dynamic.h5')
    if not os.path.exists(d) or 'stationary' not in str(s.keys()) and 'A' not in s:
        pass
    A = s.get('stationary')
    if A is None or not os.path.exists(d):
        print('skip', f, list(s.keys())[:10]); continue
    res = DynamicResults.from_hdf5(d)
    n = res['neutron_density']
    c = res['precursor_weight'] / res.initial[:, 1:2]
    for lab, y, t in (('neutron', n, res.midpoints), ('precursor', c, res.times)):
        a = np.array([np.polyfit(t, yr, 1)[0] for yr in y])
        m, se = a.mean(), a.std(ddof=1) / np.sqrt(len(a))
        st = A[lab]
        key = os.path.relpath(os.path.dirname(f), BV) + ' ' + lab
        out['stationarity'][key] = {'stored': [st['slope_per_s'], st['slope_std'], st['z']],
                                    'recomputed': [m, se, m / se], 'R': len(a)}
        print(f"stat {key:45s} stored z {st['z']:+.2f} | recomputed z {m/se:+.2f} (R={len(a)})")
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
