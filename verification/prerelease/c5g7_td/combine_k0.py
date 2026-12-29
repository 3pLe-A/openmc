import json, h5py, glob, numpy as np
S = json.load(open('static_3d.json')); Q = json.load(open('diag_static3d.json')); C = json.load(open('confirm_k0.json'))
r = [S['k0']['k'], Q['k0b']] + [C[k] for k in sorted(C)]; assert len(r) == 5
nb = np.array([1000, 2000, 400, 400, 400.]); k, s = np.array(r).T; w = nb/nb.sum(); m = w @ k; e = ((w*s)**2).sum()**.5
chi = (((k - m)/s)**2).sum(); err = max(1.10*e, e*(chi/4)**.5); d = dict(runs=r, k0=m, stated=e, chi2=chi, dof=4, err=err)
json.dump(d, open('k0_pooled.json', 'w'), indent=1); print(json.dumps(d, indent=1))
