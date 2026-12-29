"""Step 1 analysis: compare statepoints of develop and dynamic-mc builds.

For every benchmark: k (combined), its std, per-generation k, the final
fission source bank (positions, energies, weights; bitwise), and the
global tallies. Writes nonreg_eig/summary.json.
"""
import glob
import json
import os
import sys

import h5py
import numpy as np

B = os.path.expandvars('$OPENMC_TD_ROOT/benchmarks_validation/nonreg_eig')
sub = sys.argv[1] if len(sys.argv) > 1 else ''


def sp_of(d):
    f = sorted(glob.glob(os.path.join(d, 'statepoint.*.h5')))
    return f[-1] if f else None


def load(sp):
    with h5py.File(sp, 'r') as f:
        out = {'k_generation': f['k_generation'][()],
               'k_combined': f['k_combined'][()],
               'global_tallies': f['global_tallies'][()],
               'n_realizations': int(f['n_realizations'][()])}
        if 'source_bank' in f:
            out['source_bank'] = f['source_bank'][()]
    return out


lst = [l.strip() for l in open(os.path.expandvars(
    '$OPENMC_TD_ROOT/benchmarks_validation/scripts/nonreg_list')) if l.strip()]
rows = []
for b in lst:
    a = sp_of(os.path.join(B, sub, 'openmc-develop', 'benchmarks', b))
    c = sp_of(os.path.join(B, sub, 'openmc-td', 'benchmarks', b))
    if not a or not c:
        continue
    A, C = load(a), load(c)
    r = {'benchmark': b,
         'k_develop': A['k_combined'].tolist(), 'k_dynamic': C['k_combined'].tolist(),
         'dk': float(C['k_combined'][0] - A['k_combined'][0]),
         'dk_over_sigma': float((C['k_combined'][0] - A['k_combined'][0]) / A['k_combined'][1]),
         'k_bitwise_equal': bool(np.array_equal(A['k_combined'], C['k_combined'])),
         'k_generation_max_abs_diff': float(np.max(np.abs(A['k_generation'] - C['k_generation']))),
         'k_generation_bitwise_equal': bool(np.array_equal(A['k_generation'], C['k_generation'])),
         'global_tallies_max_rel_diff': float(np.max(np.abs(A['global_tallies'] - C['global_tallies']) /
                                                     np.maximum(np.abs(A['global_tallies']), 1e-300))),
         }
    if 'source_bank' in A and 'source_bank' in C:
        r['source_bank_bitwise_equal'] = bool(A['source_bank'].tobytes() == C['source_bank'].tobytes())
        r['source_bank_size'] = int(len(A['source_bank']))
    rows.append(r)
    print(f"{b:40s} dk={r['dk']:+.2e} ({r['dk_over_sigma']:+.1e} sigma) "
          f"k_gen maxdiff={r['k_generation_max_abs_diff']:.1e} "
          f"bank_equal={r.get('source_bank_bitwise_equal')}")
json.dump(rows, open(os.path.join(B, sub, 'summary.json'), 'w'), indent=1)
