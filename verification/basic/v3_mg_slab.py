"""Verification 3: two-group reflected slab reactor, absorber step, vs PK.

80 cm fuel slab with 20 cm reflectors (vacuum outside, reflective in y/z),
2 energy groups, 6 delayed groups (Keepin), chi_delayed = chi_prompt.
At t=0 the thermal absorption cross section of the whole fuel region is
changed (fuel material swapped through openmc.lib), i.e. a uniform
"soluble absorber" step.

Point-kinetics parameters:
  * beta_eff = beta exactly (identical prompt and delayed spectra and beta
    uniform in the fuel), lambda_i from the library;
  * Lambda_eff (adjoint weighted) from a 1/v-absorber perturbation:
    adding alpha/v_g to Sigma_a,g everywhere changes the reactivity by
    exactly -alpha*Lambda_eff to first order, so
    Lambda_eff = (1/k_alpha - 1/k_0)/alpha;
  * rho = 1/k_0 - 1/k_1 from eigenvalue runs of the perturbed state.
Differences between dynamic MC and PK therefore contain the PK (shape)
approximation, which should be small for a uniform perturbation.

Usage: python v3_mg_slab.py [replicas] [N] [t_end]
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

REPLICAS = int(sys.argv[1]) if len(sys.argv) > 1 else 8
N = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
T_END = float(sys.argv[3]) if len(sys.argv) > 3 else 0.2
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))
INV_V = np.array([1.0e-7, 4.0e-6])     # 1/v [s/cm] (fast, thermal)
ALPHA = 80.0                           # 1/v absorber strength [1/s]
CASES = {'pos': 0.9975, 'neg': 1.005}  # multipliers of fuel Sigma_a,2
TIMES = np.unique(np.concatenate([np.linspace(0, 0.02, 11),
                                  np.linspace(0.02, T_END, 19)]))
WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'v3_mg_slab')

FUEL = dict(sa=[0.009, 0.08], nsf=[0.0055, 0.1], sf=[0.0022, 0.04],
            s12=0.0185, st=[0.25, 0.9])
REFL = dict(sa=[0.0005, 0.02], nsf=[0.0, 0.0], sf=[0.0, 0.0],
            s12=0.035, st=[0.27, 1.3])


def xsdata(name, d, sa2_mult=1.0, alpha=0.0):
    groups = openmc.mgxs.EnergyGroups([0.0, 0.625, 20.0e6])
    fiss = max(d['nsf']) > 0
    xs = openmc.XSdata(name, groups, num_delayed_groups=6 if fiss else 0)
    xs.order = 0
    # Groups in OpenMC are ordered from high to low energy: g=0 fast
    sa = np.array(d['sa'], float)
    sa[1] *= sa2_mult
    sa = sa + alpha * INV_V           # 1/v absorber
    st = np.array(d['st'], float)
    s11 = st[0] - d['sa'][0] - d['s12']
    s22 = st[1] - d['sa'][1]
    tot = np.array([s11 + d['s12'], s22]) + sa
    xs.set_total(tot)
    xs.set_absorption(sa)
    xs.set_scatter_matrix(np.array([[[s11], [d['s12']]], [[0.0], [s22]]]))
    if fiss:
        xs.set_fission(d['sf'])
        xs.set_nu_fission(d['nsf'])
        xs.set_chi([1.0, 0.0])
        xs.set_beta(pk.BETA6)
        xs.set_decay_rate(pk.LAM6)
    xs.set_inverse_velocity(INV_V)
    return xs


def build_library():
    groups = openmc.mgxs.EnergyGroups([0.0, 0.625, 20.0e6])
    lib = openmc.MGXSLibrary(groups, num_delayed_groups=6)
    lib.add_xsdata(xsdata('fuel', FUEL))
    lib.add_xsdata(xsdata('refl', REFL))
    lib.add_xsdata(xsdata('fuel_v', FUEL, alpha=ALPHA))
    lib.add_xsdata(xsdata('refl_v', REFL, alpha=ALPHA))
    for c, mult in CASES.items():
        lib.add_xsdata(xsdata(f'fuel_{c}', FUEL, sa2_mult=mult))
    lib.export_to_hdf5('mgxs.h5')


def build_model(mode, fuel='fuel', refl='refl', ic=None):
    openmc.reset_auto_ids()
    names = ['fuel', 'refl', 'fuel_v', 'refl_v'] + [f'fuel_{c}' for c in CASES]
    mats = {}
    for i, n in enumerate(names):
        m = openmc.Material(name=n, material_id=i + 1)
        m.set_density('macro', 1.0)
        m.add_macroscopic(n)
        mats[n] = m
    materials = openmc.Materials(list(mats.values()))
    materials.cross_sections = 'mgxs.h5'
    xs_ = [openmc.XPlane(x) for x in (-60, -40, 40, 60, 70)]
    xs_[0].boundary_type = 'vacuum'
    xs_[3].boundary_type = 'vacuum'
    xs_[4].boundary_type = 'vacuum'
    y0, y1 = openmc.YPlane(-1, boundary_type='reflective'), openmc.YPlane(
        1, boundary_type='reflective')
    z0, z1 = openmc.ZPlane(-1, boundary_type='reflective'), openmc.ZPlane(
        1, boundary_type='reflective')
    yz = +y0 & -y1 & +z0 & -z1
    cells = [
        openmc.Cell(cell_id=1, fill=mats[refl], region=+xs_[0] & -xs_[1] & yz),
        openmc.Cell(cell_id=2, fill=mats[fuel], region=+xs_[1] & -xs_[2] & yz),
        openmc.Cell(cell_id=3, fill=mats[refl], region=+xs_[2] & -xs_[3] & yz),
    ]
    # dummy cells beyond the vacuum boundary so that every MG material gets
    # macroscopic data (never reached by particles)
    unused = [m for n, m in mats.items() if n not in (fuel, refl)]
    dz = 2.0 / len(unused)
    for i, m in enumerate(unused):
        za = openmc.ZPlane(-1 + i * dz)
        zb = openmc.ZPlane(-1 + (i + 1) * dz)
        reg = +xs_[3] & -xs_[4] & +y0 & -y1 & +za & -zb
        if i == 0:
            reg = +xs_[3] & -xs_[4] & +y0 & -y1 & +z0 & -zb
        if i == len(unused) - 1:
            reg = +xs_[3] & -xs_[4] & +y0 & -y1 & +za & -z1
        cells.append(openmc.Cell(fill=m, region=reg))
    geom = openmc.Geometry(cells)

    s = openmc.Settings()
    s.energy_mode = 'multi-group'
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box((-40, -1, -1), (40, 1, 1)))
    s.output = {'tallies': False}
    if mode == 'eigen_ic':
        s.run_mode = 'eigenvalue'
        s.particles = 50000
        s.batches = 250
        s.inactive = 50
        s.dynamic = {'particles': 200000, 'precursors': 200000}
    elif mode == 'eigen':
        s.run_mode = 'eigenvalue'
        s.particles = 50000
        s.batches = 250
        s.inactive = 50
    else:
        s.run_mode = 'fixed source'
        s.particles = N
        s.batches = REPLICAS
        s.dynamic = {'times': TIMES, 'particles': N, 'precursors': N,
                     'initial_condition': ic}
    return openmc.Model(geom, materials, s)


def eigen(d, **kw):
    os.makedirs(d, exist_ok=True)
    sp = f'{d}/statepoint.250.h5'
    if not os.path.exists(sp):
        build_model('eigen_ic' if d == 'eigen_ic' else 'eigen',
                    **kw).export_to_model_xml(f'{d}/model.xml')
        if not os.path.exists(f'{d}/mgxs.h5'):
            os.symlink('../mgxs.h5', f'{d}/mgxs.h5')
        subprocess.run(['openmc', '-s', str(THREADS)], cwd=d, check=True,
                       stdout=open(f'{d}/out.txt', 'w'))
    return openmc.StatePoint(sp).keff


def transient(case):
    by_name = {m.name: m for m in openmc.lib.materials.values()}
    fuel_cell = openmc.lib.cells[2]

    def before_step(step, t0, t1):
        if step == 0:
            fuel_cell.fill = by_name[f'fuel_{case}']

    def before_replica(r):
        fuel_cell.fill = by_name['fuel']

    return openmc.lib.run_dynamic(before_step=before_step,
                                  before_replica=before_replica)


def main():
    os.makedirs(WORK, exist_ok=True)
    os.chdir(WORK)
    if not os.path.exists('mgxs.h5'):
        build_library()
    t0 = time.time()
    k0 = eigen('eigen_ic')
    ka = eigen('eigen_inv_v', fuel='fuel_v', refl='refl_v')
    Lambda = (1 / ka.n - 1 / k0.n) / ALPHA
    sLambda = np.hypot(ka.s / ka.n ** 2, k0.s / k0.n ** 2) / ALPHA
    beta = pk.BETA6.sum()
    summary = {'k0': [k0.n, k0.s], 'k_alpha': [ka.n, ka.s],
               'Lambda_eff': Lambda, 'Lambda_eff_std': sLambda,
               'beta_eff': beta, 'eigen_wall_s': None, 'cases': {},
               'replicas': REPLICAS, 'N': N}
    print('k0', k0, 'k_alpha', ka, 'Lambda_eff', Lambda, '+/-', sLambda)
    for case in CASES:
        k1 = eigen(f'eigen_{case}', fuel=f'fuel_{case}')
        rho = 1 / k0.n - 1 / k1.n
        srho = np.hypot(k0.s / k0.n ** 2, k1.s / k1.n ** 2)
        summary['cases'][case] = {'k1': [k1.n, k1.s], 'rho': rho,
                                  'rho_std': srho, 'rho_over_beta': rho / beta}
        print(case, 'rho', rho, '+/-', srho, rho / beta)
    summary['eigen_wall_s'] = time.time() - t0

    ic = os.path.abspath('eigen_ic/initial_condition.h5')
    for case in CASES:
        d = os.path.join(WORK, f'transient_{case}')
        os.makedirs(d, exist_ok=True)
        build_model('fixed source', ic=ic).export_to_model_xml(
            os.path.join(d, 'model.xml'))
        if not os.path.exists(os.path.join(d, 'mgxs.h5')):
            os.symlink('../mgxs.h5', os.path.join(d, 'mgxs.h5'))
        t = time.time()
        subprocess.run([sys.executable, os.path.abspath(__file__),
                        str(REPLICAS), str(N), str(T_END), '--transient', case],
                       cwd=d, check=True,
                       stdout=open(os.path.join(d, 'out.txt'), 'w'))
        wall = time.time() - t
        res = openmc.lib.DynamicResults.from_hdf5(os.path.join(d, 'dynamic.h5'))
        c = summary['cases'][case]
        n_avg, n_avg_s = res.mean_std('neutron_density')
        f, fs = res.mean_std('fission_rate')
        f0 = res['fission_rate'][:, 0].mean()  # not used for normalization
        for lab, rr, LL in [('', c['rho'], Lambda),
                            ('_rho_lo', c['rho'] - c['rho_std'], Lambda),
                            ('_rho_hi', c['rho'] + c['rho_std'], Lambda)]:
            ye, ya = pk.solve(TIMES, lambda s: rr, pk.BETA6, pk.LAM6, LL)
            c['pk_n_avg' + lab] = ya[:, 0].tolist()
        c.update({'t': res.times.tolist(), 't_mid': res.midpoints.tolist(),
                  'n_avg_mc': n_avg.tolist(), 'n_avg_std': n_avg_s.tolist(),
                  'fission_mc': f.tolist(), 'fission_std': fs.tolist(),
                  'wall_s': wall,
                  'source_particles_per_replica':
                      float(res['n_source'].sum(axis=1).mean())})
        c['z_n_avg'] = ((n_avg - np.array(c['pk_n_avg'])) / n_avg_s).tolist()
        c['particles_per_s'] = c['source_particles_per_replica'] * REPLICAS / wall
        print(case, 'z', np.round(c['z_n_avg'], 2), 'wall', wall)
    with open('summary.json', 'w') as fh:
        json.dump(summary, fh, indent=1)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    for ax, (case, c) in zip(axes, summary['cases'].items()):
        t = np.array(c['t_mid']) * 1e3
        ax.fill_between(t, c['pk_n_avg_rho_lo'], c['pk_n_avg_rho_hi'],
                        color='0.8', label='PK, ρ ± 1σ(ρ)')
        ax.plot(t, c['pk_n_avg'], 'k-', label='PK (β, Λ_eff from 1/v pert.)')
        ax.errorbar(t, c['n_avg_mc'], yerr=2 * np.array(c['n_avg_std']),
                    fmt='o', ms=3, label='dynamic MC ±2σ')
        ax.set_xlabel('time [ms]')
        ax.set_ylabel('n(t)/n(0) (step average)')
        ax.set_title(f"2-group slab, ρ = {c['rho_over_beta']:+.2f} β")
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig('v3_mg_slab.png', dpi=130)


if __name__ == '__main__':
    if '--transient' in sys.argv:
        case = sys.argv[sys.argv.index('--transient') + 1]
        openmc.lib.init(['-s', str(THREADS)])
        transient(case)
        openmc.lib.finalize()
    else:
        main()
