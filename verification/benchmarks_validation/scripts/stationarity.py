"""Step 4: stationarity of dynamic mode on analytic critical problems
(Sood, Forster & Parsons, LA-13511 / Prog. Nucl. Energy 42 (2003) 55;
cross sections and critical dimensions from mit-crpg/benchmarks
mg-criticality, k = 1 exactly).

A synthetic delayed group (beta = 0.0065, lambda = 0.08 1/s, chi_d = chi)
is added while the total nu-fission is unchanged, so k stays exactly 1.
Inverse velocities are scaled to give several prompt generation times.

Part A (stationarity): eigenvalue run writes the equilibrium initial
condition (neutrons + precursors); a dynamic run with nu/k0 follows the
system for T = min(5 s, 5e4 Lambda).  Neutron (step-average density) and
precursor populations must be flat: per-replica least-squares slope of
y(t)/y(0) vs t, mean +- std/sqrt(R), z = mean/sigma.  Also reports the
change of population between the first and last quarter of the run.

Part B (convergence): dynamic run started from a non-equilibrium source
(neutrons only, uniform in the outer 10 % of the fuel, no precursors);
the spatial fission shape in each census interval (TimeFilter x
MeshFilter tally) is compared with the fundamental mode from the eigenvalue
run (chi^2/ndf -> 1 when converged).

Usage: python stationarity.py [case ...]
"""
import json
import os
import subprocess
import sys
import time

import numpy as np
import openmc

WORK = os.environ.get('WORK_DIR', os.path.expandvars('$OPENMC_TD_ROOT/benchmarks_validation/stationarity'))
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))
BETA, LAM = 0.0065, 0.08
N = int(os.environ.get('N_STAT', '20000'))
REPLICAS = int(os.environ.get('REPLICAS', '8'))
NMESH = 40
N_STEPS = int(os.environ.get('N_STEPS', '24'))   # census intervals in part A

G1 = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
G2 = openmc.mgxs.EnergyGroups([0.0, 0.625, 20.0e6])

# Sood et al. data (copied from mit-crpg/benchmarks mg-criticality/make_library.py)
# scatter[gin, gout]
XS = {
    'PUa': dict(g=G1, nu=[3.24], fiss=[0.0816], cap=[0.019584],
                scat=[[0.225216]], tot=[0.32640], chi=[1.0]),
    'Ua': dict(g=G1, nu=[2.70], fiss=[0.065280], cap=[0.013056],
               scat=[[0.248064]], tot=[0.32640], chi=[1.0]),
    'Pu2': dict(g=G2, nu=[3.10, 2.93], fiss=[0.0936, 0.08544],
                cap=[0.00480, 0.0144], scat=[[0.0792, 0.0432], [0.0, 0.23616]],
                tot=[0.2208, 0.3360], chi=[0.575, 0.425]),
    'URRb0': dict(g=G2, nu=[2.5, 2.5], fiss=[0.000836, 0.029564],
                  cap=[0.001104, 0.024069],
                  scat=[[0.838920, 0.046350], [0.000767, 2.918300]],
                  tot=[0.88721, 2.9727], chi=[1.0, 0.0]),
    'H2Oa': dict(g=G2, nu=None, fiss=None, cap=[0.00074, 0.018564],
                 scat=[[0.839750, 0.04749], [0.000336, 2.96760]],
                 tot=[0.88798, 2.9865], chi=None),
}
# name: (materials, geometry, radii, Sood case)
CASES = {
    'PUa-1-0-SL': (['PUa'], 'SL', [1.853722], 'case 2'),
    'Ua-1-0-SP': (['Ua'], 'SP', [7.428998], 'case 12'),
    'PU-2-0-SP': (['Pu2'], 'SP', [5.231567], 'PU-2-0-SP'),
    'URRb-H2Oa(1)-2-0-SL': (['URRb0', 'H2Oa'], 'SL', [6.696802, 7.822954],
                            'case 58'),
}
# fast/thermal inverse velocity ratio for 2 groups
INV_V_SHAPE = {1: [1.0], 2: [1.0, 20.0]}


def xsdata(name, inv_v_scale):
    d = XS[name]
    g = d['g']
    ng = g.num_groups
    fiss = d['fiss'] is not None
    xs = openmc.XSdata(name, g, num_delayed_groups=1 if fiss else 0)
    xs.order = 0
    cap = np.array(d['cap'])
    absn = cap + (np.array(d['fiss']) if fiss else 0.0)
    xs.set_total(np.array(d['tot']))
    xs.set_absorption(absn)
    xs.set_scatter_matrix(np.array(d['scat'])[:, :, None])
    if fiss:
        xs.set_fission(np.array(d['fiss']))
        xs.set_nu_fission(np.array(d['nu']) * np.array(d['fiss']))
        xs.set_chi(np.array(d['chi']))
        xs.set_beta(np.array([BETA]))
        xs.set_decay_rate(np.array([LAM]))
    xs.set_inverse_velocity(inv_v_scale * np.array(INV_V_SHAPE[ng]))
    return xs


def fuel_nusf(name):
    d = XS[name]
    return np.dot(d['nu'], d['fiss']) / len(d['fiss'])


def build(case, mode, inv_v, ic=None, T=None, times=None, keff=None):
    mats_names, geom, rad, _ = CASES[case]
    openmc.reset_auto_ids()
    lib = openmc.MGXSLibrary(XS[mats_names[0]]['g'], num_delayed_groups=1)
    for n in mats_names:
        lib.add_xsdata(xsdata(n, inv_v))
    lib.export_to_hdf5('mgxs.h5')
    mats = []
    for n in mats_names:
        m = openmc.Material(name=n)
        m.set_density('macro', 1.0)
        m.add_macroscopic(n)
        mats.append(m)
    materials = openmc.Materials(mats)
    materials.cross_sections = 'mgxs.h5'
    if geom == 'SL':
        xp = [openmc.XPlane(0.0, boundary_type='reflective')]
        xp += [openmc.XPlane(r) for r in rad]
        xp[-1].boundary_type = 'vacuum'
        yz = (+openmc.YPlane(-1, boundary_type='reflective') &
              -openmc.YPlane(1, boundary_type='reflective') &
              +openmc.ZPlane(-1, boundary_type='reflective') &
              -openmc.ZPlane(1, boundary_type='reflective'))
        cells = [openmc.Cell(fill=m, region=+xp[i] & -xp[i + 1] & yz)
                 for i, m in enumerate(mats)]
        mesh = openmc.RegularMesh()
        mesh.lower_left, mesh.upper_right = [0, -1, -1], [rad[-1], 1, 1]
        mesh.dimension = [NMESH, 1, 1]
        fuel_box = ((0, -1, -1), (rad[0], 1, 1))
        edge_box = ((0.9 * rad[0], -1, -1), (rad[0], 1, 1))
    else:
        sph = [openmc.Sphere(r=r) for r in rad]
        sph[-1].boundary_type = 'vacuum'
        cells = [openmc.Cell(fill=mats[0], region=-sph[0])]
        mesh = openmc.SphericalMesh(np.linspace(0, rad[-1], NMESH + 1))
        fuel_box = ((-rad[0],) * 3, (rad[0],) * 3)
        edge_box = None
    geometry = openmc.Geometry(cells)
    s = openmc.Settings()
    s.energy_mode = 'multi-group'
    s.output = {'tallies': False}
    t = openmc.Tally(name='shape')
    t.filters = [openmc.MeshFilter(mesh)]
    t.scores = ['fission']
    if mode == 'eigen':
        s.run_mode = 'eigenvalue'
        s.particles, s.inactive, s.batches = 50000, 100, 300
        s.source = openmc.IndependentSource(space=openmc.stats.Box(*fuel_box),
                                            constraints={'fissionable': True})
        s.dynamic = {'particles': 200000, 'precursors': 200000}
    else:
        s.run_mode = 'fixed source'
        s.particles, s.batches = N, REPLICAS
        s.dynamic = {'times': list(times), 'particles': N, 'precursors': N}
        if ic is not None:
            s.dynamic['initial_condition'] = ic
            if keff is not None:
                s.dynamic['keff'] = keff
            s.source = openmc.IndependentSource(space=openmc.stats.Box(*fuel_box))
        else:
            if edge_box is not None:
                sp = openmc.stats.Box(*edge_box)
            else:  # spherical shell 0.9 r .. r
                sp = openmc.stats.SphericalIndependent(
                    openmc.stats.PowerLaw(0.9 * rad[0], rad[0], 2),
                    openmc.stats.Uniform(-1, 1), openmc.stats.Uniform(0, 2 * np.pi))
            s.source = openmc.IndependentSource(space=sp)
            s.dynamic['keff'] = 1.0
            t.filters = [openmc.TimeFilter(times), openmc.MeshFilter(mesh)]
    return openmc.Model(geometry, materials, s, openmc.Tallies([t]))


def run(d):
    t = time.time()
    with open(os.path.join(d, 'out.txt'), 'w') as fh:
        subprocess.run(['openmc', '-s', str(THREADS)], cwd=d, check=True,
                       stdout=fh, stderr=subprocess.STDOUT)
    return time.time() - t


def in_dir(d, fn):
    os.makedirs(d, exist_ok=True)
    cwd = os.getcwd()
    os.chdir(d)
    try:
        return fn()
    finally:
        os.chdir(cwd)


def slope(y, t):
    """Per-replica LS slope of y/y0, mean +- sem."""
    a = np.array([np.polyfit(t, yr, 1)[0] for yr in y])
    return a.mean(), a.std(ddof=1) / np.sqrt(len(a))


def do_case(case, Lam):
    import openmc.lib
    mats_names = CASES[case][0]
    # 1/v scale: in a single-region 1-group critical system Lambda = (1/v)/nuSf
    ng = XS[mats_names[0]]['g'].num_groups
    inv_v = Lam * fuel_nusf(mats_names[0]) if ng == 1 else Lam * 0.1
    root = os.path.join(WORK, case, f'L{Lam:.0e}')
    out = {'case': case, 'sood': CASES[case][3], 'Lambda_nominal': Lam,
           'inv_v_scale': inv_v}
    # eigen + IC
    d = os.path.join(root, 'eigen')
    sp = os.path.join(d, 'statepoint.300.h5')
    if not os.path.exists(sp):
        in_dir(d, lambda: build(case, 'eigen', inv_v).export_to_model_xml())
        out['eigen_wall_s'] = run(d)
    with openmc.StatePoint(sp) as s:
        out['k0'] = [s.keff.n, s.keff.s]
        shape0 = s.get_tally(name='shape')
        f0 = shape0.mean.ravel()
        f0s = shape0.std_dev.ravel()
    # A: stationarity
    T = min(2.0, 2e4 * Lam)
    times = np.linspace(0, T, N_STEPS + 1)
    d = os.path.join(root, 'stationary')
    if not os.path.exists(os.path.join(d, 'dynamic.h5')):
        ic = os.path.join(root, 'eigen', 'initial_condition.h5')
        # nu divided by the exact analytic k = 1 (not by the k0 estimate stored
        # in the IC file, whose statistical error would act as a reactivity)
        in_dir(d, lambda: build(case, 'dyn', inv_v, ic=ic, times=times,
                                keff=1.0).export_to_model_xml())
        out['stationary_wall_s'] = run(d)
    res = openmc.lib.DynamicResults.from_hdf5(os.path.join(d, 'dynamic.h5'))
    tm = np.asarray(res.midpoints)
    te = np.asarray(res.times)
    n = np.asarray(res['neutron_density'])            # / n(0)
    c = np.asarray(res['precursor_weight'])
    c = c / np.asarray(res.initial)[:, 1:2]           # / C(0)
    nu_f = np.asarray(res['nu_fission_rate'])
    A = {}
    for lab, y, t in (('neutron', n, tm), ('precursor', c, te)):
        m, s_ = slope(y, t)
        q = len(t) // 4
        first, last = y[:, :q].mean(axis=1), y[:, -q:].mean(axis=1)
        dl = last - first
        A[lab] = {'slope_per_s': m, 'slope_std': s_, 'z': m / s_,
                  'rel_change_over_T': m * T, 'rel_change_std': s_ * T,
                  'last_minus_first_quarter': [dl.mean(), dl.std(ddof=1) / np.sqrt(len(dl))],
                  'mean': y.mean(axis=0).tolist(),
                  'std': (y.std(axis=0, ddof=1) / np.sqrt(y.shape[0])).tolist()}
    # generation time realized in the transient: n / (nu F / k0)
    Lam_dyn = (n.mean() / nu_f.mean())
    A.update(T=T, t_mid=tm.tolist(), t_end=te.tolist(),
             Lambda_from_transient=Lam_dyn,
             C_over_n_initial=float(np.asarray(res.initial)[:, 1].mean()),
             C_over_n_exact_1region=BETA / (LAM * Lam_dyn))
    out['stationary'] = A
    # B: convergence from a non-equilibrium source
    tB = np.concatenate([[0.0], np.geomspace(Lam * 0.1, Lam * 2e3, 30)])
    d = os.path.join(root, 'convergence')
    if not os.path.exists(os.path.join(d, 'per_replica.npy')):
        in_dir(d, lambda: build(case, 'dyn', inv_v, times=tB)
               .export_to_model_xml())
        t0 = time.time()
        with open(os.path.join(d, 'out.txt'), 'w') as fh:
            subprocess.run([sys.executable, os.path.abspath(__file__),
                            '--conv-run'], cwd=d, check=True, stdout=fh,
                           stderr=subprocess.STDOUT)
        out['convergence_wall_s'] = time.time() - t0
    pr = np.load(os.path.join(d, 'per_replica.npy'))   # (R, time*mesh)
    pr = pr.reshape(pr.shape[0], len(tB) - 1, -1)
    q = f0 / f0.sum()
    qe = f0s / f0.sum()
    chi2, dmean = [], []
    for i in range(pr.shape[1]):
        tot = pr[:, i, :].sum(axis=1)
        good = tot > 0
        if good.sum() < 2:
            chi2.append(None)
            dmean.append(None)
            continue
        shp = pr[good, i, :] / tot[good, None]        # per-replica shapes
        p = shp.mean(axis=0)
        pe = shp.std(axis=0, ddof=1) / np.sqrt(good.sum())
        ok = pe > 0
        chi2.append(float(np.sum((p[ok] - q[ok]) ** 2 /
                                 (pe[ok] ** 2 + qe[ok] ** 2)) / ok.sum()))
        # first spatial moment (mean position/radius of fission) vs fundamental
        xc = (np.arange(len(q)) + 0.5) / len(q)
        mom = shp @ xc
        dmean.append([float(mom.mean() - q @ xc),
                      float(mom.std(ddof=1) / np.sqrt(len(mom)))])
    m = pr.mean(axis=0)
    resB = openmc.lib.DynamicResults.from_hdf5(os.path.join(d, 'dynamic.h5'))
    out['convergence'] = {'t_end': list(tB[1:]), 'chi2_ndf_shape': chi2,
                          'mean_position_minus_fundamental': dmean,
                          'ndf': int(len(q)),
                          'neutron_weight': np.asarray(resB['neutron_weight']).mean(axis=0).tolist(),
                          'precursor_weight': np.asarray(resB['precursor_weight']).mean(axis=0).tolist(),
                          'fundamental_shape': (f0 / f0.sum()).tolist(),
                          'early_shape': (m[0] / m[0].sum()).tolist() if m[0].sum() > 0 else None,
                          'late_shape': (m[-1] / m[-1].sum()).tolist()}
    with open(os.path.join(root, 'summary.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    print(case, Lam, 'k0', out['k0'], 'n z', A['neutron']['z'], 'C z',
          A['precursor']['z'], 'Lam_dyn', Lam_dyn, 'chi2 last', chi2[-3:],
          flush=True)
    return out


# (the first two PUa runs used 40 census intervals, the others 24)
PLAN = [('PUa-1-0-SL', 1e-6), ('PUa-1-0-SL', 1e-5), ('PUa-1-0-SL', 1e-4),
        ('Ua-1-0-SP', 1e-5), ('PU-2-0-SP', 1e-5),
        ('URRb-H2Oa(1)-2-0-SL', 1e-6), ('URRb-H2Oa(1)-2-0-SL', 1e-4)]

def conv_run():
    """Run the convergence transient in-process and store per-replica
    tally sums (difference of the cumulative sums after each replica)."""
    import openmc.lib
    openmc.lib.init(['-s', str(THREADS)])
    tally = list(openmc.lib.tallies.values())[0]
    snaps = []

    def before_replica(r):
        snaps.append(tally.results[:, 0, 1].copy())

    openmc.lib.run_dynamic(before_replica=before_replica, finalize=False)
    snaps.append(tally.results[:, 0, 1].copy())
    openmc.lib.simulation_finalize()
    openmc.lib.finalize()
    np.save('per_replica.npy', np.diff(np.array(snaps), axis=0))


if __name__ == '__main__':
    if '--conv-run' in sys.argv:
        conv_run()
        sys.exit()
    sel = sys.argv[1:]
    for case, Lam in PLAN:
        if sel and case not in sel:
            continue
        do_case(case, Lam)
