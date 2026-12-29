"""Verification 2: AZURV1 analytic benchmark (Ganapol, LA-UR-01-1854).

Plane isotropic burst at x=0, t=0 in an infinite homogeneous one-group medium
with isotropic scattering, Sigma_t = 1 /cm, v = 1 cm/s, and c secondaries per
collision. No delayed neutrons. The scalar flux is

  phi(x,t) = e^{-t}/(2t) [1 + c t/(4 pi) (1-eta^2) int_0^pi sec^2(u/2)
               Re( xi^2 exp(c t (1-eta^2) xi / 2) ) du ],   |eta| = |x/t| < 1
  xi = (ln q + i u)/(eta + i tan(u/2)),  q = (1+eta)/(1-eta).

Here c = 1.1 (supercritical: total population grows as exp((c-1) t)).
The dynamic mode is exercised with census (and combing) every 0.5 s; flux is
tallied with a track-length estimator in narrow time bins around t=1, 5, 10 s
and compared with the analytic solution averaged over the same bins.

Usage: python v2_azurv1.py [replicas] [N] [c]
"""
import json
import os
import sys
import time

import numpy as np
from scipy.integrate import quad

import openmc
import openmc.lib

REPLICAS = int(sys.argv[1]) if len(sys.argv) > 1 else 10
N = int(sys.argv[2]) if len(sys.argv) > 2 else 1_000_000
C = float(sys.argv[3]) if len(sys.argv) > 3 else 1.1
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))
T_EVAL = [1.0, 5.0, 10.0]
HALF = 0.05          # half width of the time bins [s]
XMAX = 12.0
DX = 0.2
WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    f'v2_azurv1_c{C:g}')


def phi_exact(x, t, c=C):
    eta = x / t
    if abs(eta) >= 1.0:
        return 0.0
    q = (1 + eta) / (1 - eta)

    def integrand(u):
        xi = (np.log(q) + 1j * u) / (eta + 1j * np.tan(u / 2))
        return (1.0 / np.cos(u / 2) ** 2 *
                (xi ** 2 * np.exp(c * t * (1 - eta ** 2) * xi / 2)).real)

    val, _ = quad(integrand, 0.0, np.pi, limit=400)
    return np.exp(-t) / (2 * t) * (1 + c * t / (4 * np.pi) * (1 - eta ** 2) * val)


def phi_bin_avg(x0, x1, t0, t1, nx=8, nt=8):
    """Average of the analytic flux over a space-time bin (Gauss-Legendre)."""
    gx, wx = np.polynomial.legendre.leggauss(nx)
    gt, wt = np.polynomial.legendre.leggauss(nt)
    xs = 0.5 * (x1 - x0) * gx + 0.5 * (x1 + x0)
    ts = 0.5 * (t1 - t0) * gt + 0.5 * (t1 + t0)
    tot = 0.0
    for t, a in zip(ts, wt):
        for x, b in zip(xs, wx):
            tot += a * b * phi_exact(x, t)
    return tot / 4.0


def build_model():
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    lib = openmc.MGXSLibrary(groups)
    xs = openmc.XSdata('azurv1', groups)
    xs.order = 0
    # Sigma_t = 1 = Sigma_s + Sigma_f (no capture), nu = 1.2:
    # c = Sigma_s + nu*Sigma_f = 0.5 + 0.6 = 1.1 for C = 1.1
    nu = 1.2
    sig_f = (C - 1.0) / (nu - 1.0) if C > 1.0 else 0.0
    sig_s = 1.0 - sig_f if C > 1.0 else C
    xs.set_total([1.0])
    xs.set_absorption([1.0 - sig_s])
    xs.set_scatter_matrix(np.array([[[sig_s]]]))
    xs.set_fission([sig_f])
    xs.set_nu_fission([nu * sig_f])
    xs.set_chi([1.0])
    xs.set_inverse_velocity([1.0])
    lib.add_xsdata(xs)
    lib.export_to_hdf5('mgxs.h5')

    mat = openmc.Material()
    mat.set_density('macro', 1.0)
    mat.add_macroscopic('azurv1')
    mats = openmc.Materials([mat])
    mats.cross_sections = 'mgxs.h5'
    xl = openmc.XPlane(-XMAX, boundary_type='vacuum')
    xr = openmc.XPlane(XMAX, boundary_type='vacuum')
    yl = openmc.YPlane(-1, boundary_type='reflective')
    yr = openmc.YPlane(1, boundary_type='reflective')
    zl = openmc.ZPlane(-1, boundary_type='reflective')
    zr = openmc.ZPlane(1, boundary_type='reflective')
    cell = openmc.Cell(fill=mat, region=+xl & -xr & +yl & -yr & +zl & -zr)
    geom = openmc.Geometry([cell])

    s = openmc.Settings()
    s.energy_mode = 'multi-group'
    s.run_mode = 'fixed source'
    s.particles = N
    s.batches = REPLICAS
    s.source = openmc.IndependentSource(
        space=openmc.stats.CartesianIndependent(
            openmc.stats.Discrete([0.0], [1.0]), openmc.stats.Uniform(-1, 1),
            openmc.stats.Uniform(-1, 1)),
        angle=openmc.stats.Isotropic())
    times = np.arange(0.0, 10.51, 0.5)
    s.dynamic = {'times': times, 'particles': N, 'precursors': 1}
    s.output = {'tallies': False}

    mesh = openmc.RegularMesh()
    mesh.lower_left = (-XMAX, -1, -1)
    mesh.upper_right = (XMAX, 1, 1)
    mesh.dimension = (int(2 * XMAX / DX), 1, 1)
    edges = []
    for t in T_EVAL:
        edges += [t - HALF, t + HALF]
    tally = openmc.Tally(name='flux')
    tally.filters = [openmc.MeshFilter(mesh), openmc.TimeFilter(edges)]
    tally.scores = ['flux']
    tally.estimator = 'tracklength'
    return openmc.Model(geom, mats, s, openmc.Tallies([tally]))


def main():
    os.makedirs(WORK, exist_ok=True)
    os.chdir(WORK)
    model = build_model()
    model.export_to_model_xml()
    t = time.time()
    openmc.lib.init(['-s', str(THREADS)])
    res = openmc.lib.run_dynamic()
    openmc.lib.finalize()
    wall = time.time() - t

    sp = openmc.StatePoint(f'statepoint.{REPLICAS}.h5')
    tal = sp.get_tally(name='flux')
    nx = int(2 * XMAX / DX)
    mean = tal.mean.reshape(nx, 2 * len(T_EVAL) - 1)
    std = tal.std_dev.reshape(nx, 2 * len(T_EVAL) - 1)
    area = 4.0
    norm = 1.0 / (DX * 2 * HALF * area)
    x_edges = np.linspace(-XMAX, XMAX, nx + 1)
    xc = 0.5 * (x_edges[1:] + x_edges[:-1])
    out = {'c': C, 'N': N, 'replicas': REPLICAS, 'wall_s': wall,
           'source_particles': float(res['n_source'].sum(axis=1).mean()),
           'times': {}}
    out['particles_per_s'] = out['source_particles'] * REPLICAS / wall
    for k, t in enumerate(T_EVAL):
        j = 2 * k
        mc = mean[:, j] * norm
        sd = std[:, j] * norm
        ex = np.array([phi_bin_avg(x_edges[i], x_edges[i + 1], t - HALF,
                                   t + HALF) for i in range(nx)])
        sel = (np.abs(xc) < t - DX) & (sd > 0)
        z = (mc[sel] - ex[sel]) / sd[sel]
        tot_mc = (mean[:, j].sum()) / (2 * HALF * area)
        tot_ex = np.exp((C - 1) * t)   # integral of phi over x (v=1)
        out['times'][str(t)] = {
            'x': xc.tolist(), 'mc': mc.tolist(), 'std': sd.tolist(),
            'exact': ex.tolist(), 'rms_z': float(np.sqrt(np.mean(z ** 2))),
            'max_abs_z': float(np.max(np.abs(z))),
            'mean_rel_err': float(np.mean(mc[sel] / ex[sel] - 1)),
            'total_mc': float(tot_mc), 'total_exact': float(tot_ex)}
        print(f't={t}: rms z={out["times"][str(t)]["rms_z"]:.2f}, '
              f'max|z|={out["times"][str(t)]["max_abs_z"]:.2f}, '
              f'int phi dx MC={tot_mc:.5f} exact={tot_ex:.5f}')
    with open('summary.json', 'w') as f:
        json.dump(out, f, indent=1)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    for t, r in out['times'].items():
        x = np.array(r['x'])
        axes[0].plot(x, r['exact'], 'k-', lw=1)
        axes[0].errorbar(x, r['mc'], yerr=2 * np.array(r['std']), fmt='.',
                         ms=3, label=f't = {t} s')
        ok = np.array(r['exact']) > 0
        axes[1].plot(x[ok], (np.array(r['mc'])[ok] / np.array(r['exact'])[ok]
                             - 1) * 100, '.', ms=3, label=f't = {t} s')
    axes[0].set_xlabel('x [cm]')
    axes[0].set_ylabel('scalar flux φ(x,t) per unit source')
    axes[0].set_title(f'AZURV1, c = {C}: dynamic MC (±2σ) vs analytic (lines)')
    axes[0].legend()
    axes[1].axhline(0, color='k', lw=0.8)
    axes[1].set_ylim(-5, 5)
    axes[1].set_xlabel('x [cm]')
    axes[1].set_ylabel('relative difference [%]')
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(f'v2_azurv1_c{C:g}.png', dpi=130)


if __name__ == '__main__':
    main()
