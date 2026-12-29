"""Compare statepoints of runs a and b: k and every tally result, bitwise and
max relative difference."""
import sys, glob, h5py, numpy as np
a, b = sys.argv[1:3]
ok = True
for case in ('ce_pin', 'ce_assembly', 'mg_2g'):
    fa = sorted(glob.glob(f'{a}/{case}/statepoint.*.h5'))[-1]
    fb = sorted(glob.glob(f'{b}/{case}/statepoint.*.h5'))[-1]
    with h5py.File(fa) as A, h5py.File(fb) as B:
        ka, kb = A['k_generation'][()], B['k_generation'][()]
        same = np.array_equal(ka, kb) and np.array_equal(A['k_combined'][()], B['k_combined'][()])
        rel = [np.max(np.abs(ka - kb) / np.abs(ka))]
        ntal = 0
        for key in A['tallies']:
            if key.startswith('tally '):
                ntal += 1
                x, y = A['tallies'][key]['results'][()], B['tallies'][key]['results'][()]
                same &= np.array_equal(x, y)
                m = np.abs(x) > 0
                rel.append(np.max(np.abs(x - y)[m] / np.abs(x[m])) if m.any() else 0.0)
        kc = A['k_combined'][()]
        print(f'{case}: k = {kc[0]:.6f} +/- {kc[1]:.6f}; k + {ntal} tallies bitwise '
              f'equal: {same}; max rel. diff {max(rel):.2e}')
        ok &= same
print('ALL BITWISE EQUAL' if ok else 'DIFFERENCES FOUND')
