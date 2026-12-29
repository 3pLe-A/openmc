"""Verification 1: infinite homogeneous multigroup medium vs exact point kinetics.

For a one-energy-group infinite medium, the transport equation integrated
over space and angle *is* the point-kinetics system with
    Lambda = 1/(v nu Sigma_f),   rho = 1 - Sigma_a/(nu Sigma_f),
so the dynamic Monte Carlo result must agree with the exact matrix-exponential
solution within statistics (no modelling error at all).

The initial condition (neutrons + precursors) is produced by an eigenvalue
run of the critical medium; at t=0 the absorption cross section is changed
(cell fill switched) to insert rho = +0.3, -0.5 or +1.2 beta.

Usage:  python v1_mg_infinite.py <n_delayed_groups 1|6> [replicas] [N]
"""
import json
import os
import subprocess
import sys
import time

import numpy as np

import openmc
import openmc.lib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pk

NDG = int(sys.argv[1]) if len(sys.argv) > 1 else 1
REPLICAS = int(sys.argv[2]) if len(sys.argv) > 2 else 10
N = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))

BETA = pk.BETA6 if NDG == 6 else pk.BETA1
LAM = pk.LAM6 if NDG == 6 else pk.LAM1
V = 2.0e4          # neutron speed [cm/s] (slow, to keep the run cheap)
NUSF = 0.05        # nu*Sigma_f [1/cm]
SIGT = 0.2         # Sigma_t [1/cm]
LAMBDA = 1.0 / (V * NUSF)  # prompt generation time = 1e-3 s
CASES = {'p03': 0.3, 'm05': -0.5, 'p12': 1.2}   # rho in units of beta
TIMES = np.unique(np.concatenate([np.linspace(0.0, 0.1, 11),
                                  np.linspace(0.1, 2.0, 39)]))

WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    f'v1_mg_infinite_dg{NDG}')


def build_library(path):
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    lib = openmc.MGXSLibrary(groups, num_delayed_groups=NDG)
    names = {'base': 0.0}
    names.update({k: v for k, v in CASES.items()})
    for name, rho_beta in names.items():
        rho = rho_beta * BETA.sum()
        siga = NUSF * (1.0 - rho)
        xs = openmc.XSdata(name, groups, num_delayed_groups=NDG)
        xs.order = 0
        xs.set_total([SIGT])
        xs.set_absorption([siga])
        xs.set_scatter_matrix(np.array([[[SIGT - siga]]]))
        xs.set_fission([NUSF / 2.5])
        xs.set_nu_fission([NUSF])
        xs.set_chi([1.0])
        xs.set_beta(BETA)
        xs.set_decay_rate(LAM)
        xs.set_inverse_velocity([1.0 / V])
        lib.add_xsdata(xs)
    lib.export_to_hdf5(path)


def build_model(mode, ic_file=None):
    openmc.reset_auto_ids()
    mats = {}
    for name in ['base'] + list(CASES):
        m = openmc.Material(name=name)
        m.set_density('macro', 1.0)
        m.add_macroscopic(name)
        mats[name] = m
    materials = openmc.Materials(list(mats.values()))
    materials.cross_sections = 'mgxs.h5'
    box = openmc.model.RectangularParallelepiped(
        -50, 50, -50, 50, -50, 50, boundary_type='reflective')
    cell = openmc.Cell(cell_id=1, fill=mats['base'], region=-box)
    # OpenMC-MG builds macroscopic data only for materials that fill a cell
    # at initialization, so every material that will be swapped in during the
    # transient is placed in a dummy shell outside the reflective box (never
    # reached by particles).
    cells = [cell]
    spheres = [openmc.Sphere(r=100.0 + 10.0 * i) for i in range(len(CASES) + 1)]
    spheres[-1].boundary_type = 'vacuum'
    cells.append(openmc.Cell(region=+box & -spheres[0]))
    for i, name in enumerate(CASES):
        cells.append(openmc.Cell(fill=mats[name],
                                 region=+spheres[i] & -spheres[i + 1]))
    geom = openmc.Geometry(cells)
    s = openmc.Settings()
    s.energy_mode = 'multi-group'
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box((-50, -50, -50), (50, 50, 50)))
    s.output = {'tallies': False}
    if mode == 'eigenvalue':
        s.run_mode = 'eigenvalue'
        s.particles = 20000
        s.batches = 60
        s.inactive = 20
        s.dynamic = {'particles': 200000, 'precursors': 200000}
    else:
        s.run_mode = 'fixed source'
        s.particles = N
        s.batches = REPLICAS
        s.dynamic = {'times': TIMES, 'particles': N, 'precursors': N,
                     'initial_condition': ic_file, 'keff': 1.0}
    return openmc.Model(geometry=geom, materials=materials, settings=s)


def run_transient(case):
    """Run in a subprocess-safe way through openmc.lib (step driver)."""
    by_name = {m.name: m for m in openmc.lib.materials.values()}
    pert = by_name[case]
    base = by_name['base']

    def before_step(step, t0, t1):
        # step insertion at t=0 (applied at the first step of every replica)
        if step == 0:
            openmc.lib.cells[1].fill = pert

    def before_replica(r):
        openmc.lib.cells[1].fill = base

    t = time.time()
    res = openmc.lib.run_dynamic(before_step=before_step,
                                 before_replica=before_replica)
    return res, time.time() - t


def main():
    os.makedirs(WORK, exist_ok=True)
    os.chdir(WORK)
    build_library('mgxs.h5')

    # ---- 1. eigenvalue run writing the initial condition
    os.makedirs('eigen', exist_ok=True)
    m = build_model('eigenvalue')
    m.export_to_model_xml('eigen/model.xml')
    os.symlink('../mgxs.h5', 'eigen/mgxs.h5') if not os.path.exists(
        'eigen/mgxs.h5') else None
    t = time.time()
    subprocess.run(['openmc', '-s', str(THREADS)], cwd='eigen', check=True,
                   stdout=open('eigen/out.txt', 'w'))
    t_eig = time.time() - t
    ic = os.path.abspath('eigen/initial_condition.h5')
    sp = openmc.StatePoint(f'eigen/statepoint.60.h5')
    keff = sp.keff

    summary = {'n_delayed_groups': NDG, 'beta': BETA.tolist(),
               'lambda': LAM.tolist(), 'Lambda': LAMBDA,
               'keff_eigen': [keff.n, keff.s], 'eigen_wall_s': t_eig,
               'replicas': REPLICAS, 'N': N, 'cases': {}}

    # IC consistency: C/n should equal sum beta_i/(lambda_i*Lambda)
    import h5py
    with h5py.File(ic, 'r') as f:
        n_tot = f['neutrons']['wgt'].sum()
        prec = f['precursors'][()]
    C_tot = prec['wgt'].sum()
    summary['ic_C_over_n'] = C_tot / n_tot
    summary['ic_C_over_n_exact'] = float((BETA / (LAM * LAMBDA)).sum())
    for g in range(NDG):
        sel = prec['delayed_group'] == g + 1
        summary.setdefault('ic_Cg_over_n', []).append(
            float(prec['wgt'][sel].sum() / n_tot))
    summary['ic_Cg_over_n_exact'] = (BETA / (LAM * LAMBDA)).tolist()

    # ---- 2. transients
    for case, rho_beta in CASES.items():
        d = os.path.join(WORK, case)
        os.makedirs(d, exist_ok=True)
        mt = build_model('fixed source', ic_file=ic)
        mt.export_to_model_xml(os.path.join(d, 'model.xml'))
        if not os.path.exists(os.path.join(d, 'mgxs.h5')):
            os.symlink('../mgxs.h5', os.path.join(d, 'mgxs.h5'))
        t = time.time()
        subprocess.run([sys.executable, os.path.abspath(__file__), str(NDG),
                        str(REPLICAS), str(N), '--transient', case], cwd=d,
                       check=True, stdout=open(os.path.join(d, 'out.txt'), 'w'))
        wall = time.time() - t

        res = openmc.lib.DynamicResults.from_hdf5(os.path.join(d, 'dynamic.h5'))
        rho = rho_beta * BETA.sum()
        y_end, y_avg = pk.solve(TIMES, lambda s: rho, BETA, LAM, LAMBDA)
        C0 = y_end[:, 1:].sum(axis=1) * 0 + pk.equilibrium(
            BETA, LAM, LAMBDA)[1:].sum()
        n_end, n_end_s = res.mean_std('neutron_weight')
        n_avg, n_avg_s = res.mean_std('neutron_density')
        c_end, c_end_s = res.mean_std('precursor_weight')
        c0_mc = res.initial[:, 1].mean()
        ex_n_end = y_end[:, 0]
        ex_n_avg = y_avg[:, 0]
        ex_c = y_end[:, 1:].sum(axis=1) / C0
        n_src = res['n_source'].sum(axis=1).mean()
        summary['cases'][case] = {
            'rho_over_beta': rho_beta,
            'inhour_roots': pk.inhour_roots(rho, BETA, LAM, LAMBDA).tolist(),
            'times': res.times.tolist(),
            'n_end_mc': n_end.tolist(), 'n_end_std': n_end_s.tolist(),
            'n_end_exact': ex_n_end.tolist(),
            'n_avg_mc': n_avg.tolist(), 'n_avg_std': n_avg_s.tolist(),
            'n_avg_exact': ex_n_avg.tolist(),
            'C_mc': (c_end / c0_mc).tolist(),
            'C_std': (c_end_s / c0_mc).tolist(),
            'C_exact': ex_c.tolist(),
            'z_n_end': ((n_end - ex_n_end) / n_end_s).tolist(),
            'z_n_avg': ((n_avg - ex_n_avg) / n_avg_s).tolist(),
            'max_rel_err_n_avg': float(np.max(np.abs(n_avg / ex_n_avg - 1))),
            'rms_z_n_avg': float(np.sqrt(np.mean(((n_avg - ex_n_avg) /
                                                  n_avg_s) ** 2))),
            'wall_s': wall,
            'source_particles_per_replica': float(n_src),
            'particles_per_s': float(n_src * REPLICAS / wall),
        }
        print(case, 'max rel err', summary['cases'][case]['max_rel_err_n_avg'],
              'rms z', summary['cases'][case]['rms_z_n_avg'], 'wall', wall)

    with open('summary.json', 'w') as f:
        json.dump(summary, f, indent=1)
    plot(summary)


def plot(summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, len(summary['cases']), figsize=(15, 7),
                             sharex=True)
    for j, (case, r) in enumerate(summary['cases'].items()):
        t = np.array(r['times'])
        ax = axes[0, j]
        ax.plot(t, r['n_avg_exact'], 'k-', label='exact PK (step avg n)')
        ax.errorbar(t, r['n_avg_mc'], yerr=2 * np.array(r['n_avg_std']),
                    fmt='o', ms=3, label='dynamic MC ±2σ')
        ax.plot(t, r['C_exact'], 'k--', label='exact C/C0')
        ax.errorbar(t, r['C_mc'], yerr=2 * np.array(r['C_std']), fmt='s',
                    ms=3, mfc='none', label='MC C/C0')
        ax.set_title(f"ρ = {r['rho_over_beta']:+.1f} β, {summary['n_delayed_groups']} DG")
        if r['rho_over_beta'] > 1:
            ax.set_yscale('log')
        ax.legend(fontsize=7)
        ax = axes[1, j]
        rel = np.array(r['n_avg_mc']) / np.array(r['n_avg_exact']) - 1
        ax.errorbar(t, rel * 100, yerr=200 * np.array(r['n_avg_std']) /
                    np.array(r['n_avg_exact']), fmt='o', ms=3)
        ax.axhline(0, color='k', lw=0.8)
        ax.set_xlabel('time [s]')
        ax.set_ylabel('rel. error n [%] (±2σ)')
    fig.tight_layout()
    fig.savefig(f'v1_mg_infinite_dg{summary["n_delayed_groups"]}.png', dpi=130)


if __name__ == '__main__':
    if '--transient' in sys.argv:
        case = sys.argv[sys.argv.index('--transient') + 1]
        openmc.lib.init(['-s', str(THREADS)])
        res, wall = run_transient(case)
        openmc.lib.finalize()
    else:
        main()
