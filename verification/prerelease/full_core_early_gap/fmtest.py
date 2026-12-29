import sys, time; from fmk import *; sys.path.insert(0, os.path.expandvars('$OPENMC_TD_ROOT/basic')); import pk
e = dict(np.load(OLD + '/eig/k1/result.npz')); bi, li = e['beta_i'], e['lam_i']
m = FM([sys.argv[1]], bi, li); t0 = time.time(); print('k tally', np.load(sys.argv[1])['k'], 'k matrix', m.k, m.kl, 'beta matrix', m.beta_fm, 'beta_eff IFP', bi.sum(), 'l mean [us]', (m.l * m.phi).sum() * 1e6)
t = np.concatenate([np.arange(0, 20, 5), np.arange(20, 101, 10)]) * 1e-3
# test 1: critical matrix started from its own mode stays constant
f = m.run(t, m.k, m.phi).sum(1); print('null (should be constant): max drift', abs(f / f[0] - 1).max())
# test 2: uniform step from its own mode = point kinetics; Lambda = adjoint-weighted lifetime / k
Lam = (m.adj * m.l) @ m.phi / (m.adj @ m.phi) ; kd = m.k * (1 - .0059); g = m.run(t, kd, m.phi).sum(1) / f[0]
p = pk.solve(t, lambda s: .0059, bi, li, Lam / m.k * kd / kd)[1][:, 0]; print('uniform step / PK - 1', np.round(g / p - 1, 4)); print('half substep change', np.abs(m.run(t, kd, m.phi, sub=80).sum(1) / f[0] / g - 1).max(), time.time() - t0, 's')
