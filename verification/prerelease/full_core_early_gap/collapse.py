"""How much does region size matter? Merge the existing 15x15x8 matrix: axially, and to 2x2 assemblies. Coarser = more artificial spreading."""
import sys; from fmk import *; sys.path.insert(0, OLD); import core, h5py
e = dict(np.load(OLD + '/eig/k1/result.npz')); fs = sorted(glob.glob(H + '/eig/fm_out_s7?/fm.npz')); kt = np.mean([np.load(f)['k'][0] for f in fs]); kd = .9816790193915018
t = np.concatenate([np.arange(0, 20, 5), np.arange(20, 101, 10)]) * 1e-3; dt = np.diff(t); Lam = float(e['Lambda'][0])
pc = h5py.File(OLD + '/eig/ic/initial_condition.h5')['precursors'][:]; h = 7.5 * core.PITCH; ix, iy = (((pc[a] + h) / core.PITCH).astype(int) for a in 'xy'); iz = ((pc['z'] - core.Z0) / (core.Z1 - core.Z0) * 8).astype(int).clip(0, 7)
z, y, x = np.unravel_index(np.arange(1800), (8, 15, 15)); r = [np.load(f) for f in fs]; S = {k: np.mean([a[k] for a in r], 0) for k in ('nu', 'nud', 'fis', 'life')}
for nm, g in {'15x15x8': z * 225 + y * 15 + x, '15x15x4': z // 2 * 225 + y * 15 + x, '15x15x1': y * 15 + x, '8x8x1 (2x2 assemblies)': (y + 1) // 2 * 8 + (x + 1) // 2}.items():
    n = g.max() + 1; M = np.zeros((n, 1800)); M[g, np.arange(1800)] = 1; o = {k: M @ S[k] @ M.T for k in ('nu', 'nud', 'fis')}; o['life'] = M @ S['life']; o['fuelled'] = np.where(o['nu'].sum(0) > 0)[0]
    f = f'/tmp/_col_{os.getpid()}.npz'; np.savez(f, **o); m = FM([f], e['beta_i'], e['lam_i'], kt, Lam); os.remove(f)
    b = np.bincount(g[iz * 225 + iy * 15 + ix], weights=pc['wgt'], minlength=n)[m.fu]; b /= b.sum(); F = m.run(t, kd, b, 60); F0 = kd * o['fis'].sum() / o['nu'].sum(); p = F.sum(1) / F0
    if n > 64: q = m.fu % 225 // 15; l = F[:, q < 7].sum(1) / F.sum(1)
    else: l = np.full(12, np.nan)
    A = lambda v, k: (v[:k] * dt[:k]).sum() / dt[:k].sum(); print(f'{nm:24s} k {m.k:.5f} worth of starting file {m.adj @ b / (m.adj @ m.phi):.4f}  power 0-5ms {p[0]:.3f}  A {A(p,4):.3f}  B {A(p,12):.3f}  lower half 0-5ms {l[0]:.4f}', flush=True)
