import sys, numpy as np, eig, core
from pilot_fc import transient
s = np.load('pilot_state.npz'); kw = dict(tips_step=[core.Z1] * 3, times=[0, .005, .01, .02], ic=eig.H + '/eig/pilot_final/initial_condition.h5', tips0=(core.Z0, core.Z0))
for th, x in (('comsol', sys.argv[1]), ('fd', '')): transient('smoke_' + th, s['T'], s, N=200, M=400, reps=2, mode='space', thermal=th, xch=x, **kw)
a, b = (np.load(f'tr/smoke_{t}/regions.npz') for t in ('comsol', 'fd'))
print('same power in step 1:', np.array_equal(a['F'][:, 0], b['F'][:, 0]), ' max |T_comsol - T_fd|', abs(a['T'] - b['T']).max(axis=(0, 2)), 'K; largest rise', (a['T'][:, -1] - a['T'][:, 0]).max(), 'K; power', a['driver'], b['driver'])
