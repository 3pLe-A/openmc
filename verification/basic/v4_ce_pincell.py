"""Verification 4: continuous-energy PWR pin cell, boron step, vs point kinetics.

Infinite lattice of UO2 pins (reflective boundaries in x, y, z). The initial
condition is written by an eigenvalue run that also estimates the IFP kinetics
parameters beta_eff (per delayed group), Lambda_eff and the effective decay
constants (decay-rate / delayed-nu-fission tallies) with the same build and
cross-section library. At t=0 the soluble boron concentration is changed
(+/- DPPM) through openmc.lib (Material.set_densities). The static reactivity
rho = 1/k0 - 1/k1 is taken from two extra eigenvalue runs. The dynamic MC
neutron population is compared with the point-kinetics solution built from
these parameters.

Usage: python v4_ce_pincell.py [replicas] [N] [t_end]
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

REPLICAS = int(sys.argv[1]) if len(sys.argv) > 1 else 10
N = int(sys.argv[2]) if len(sys.argv) > 2 else 10000
T_END = float(sys.argv[3]) if len(sys.argv) > 3 else 0.03
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))
PPM0 = 1000.0
CASES = {'minus50ppm': PPM0 - 50.0, 'plus50ppm': PPM0 + 50.0}
TIMES = np.unique(np.concatenate([np.linspace(0, 0.005, 11),
                                  np.linspace(0.005, T_END, 11)]))
WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    'v4_ce_pincell')


def water(ppm):
    """Borated light water, 0.74 g/cm3 (atom densities in atom/b-cm)."""
    m = openmc.Material(name='water', material_id=3)
    rho = 0.74
    NA = 0.6022140857
    mw = 18.0153
    n_h2o = rho * NA / mw
    m.add_nuclide('H1', 2 * n_h2o, 'ao')
    m.add_nuclide('O16', n_h2o, 'ao')
    nb = ppm * 1e-6 * rho * NA / 10.811
    m.add_nuclide('B10', 0.199 * nb, 'ao')
    m.add_nuclide('B11', 0.801 * nb, 'ao')
    m.set_density('sum')
    m.add_s_alpha_beta('c_H_in_H2O')
    return m


def boron_densities(ppm):
    rho = 0.74
    NA = 0.6022140857
    nb = ppm * 1e-6 * rho * NA / 10.811
    return ['B10', 'B11'], [0.199 * nb, 0.801 * nb]


def build_model(mode, ppm=PPM0, ic=None):
    openmc.reset_auto_ids()
    fuel = openmc.Material(name='fuel', material_id=1)
    fuel.add_element('U', 1.0, enrichment=3.1)
    fuel.add_element('O', 2.0)
    fuel.set_density('g/cm3', 10.3)
    clad = openmc.Material(name='clad', material_id=2)
    clad.add_element('Zr', 1.0)
    clad.set_density('g/cm3', 6.55)
    mod = water(ppm)
    mats = openmc.Materials([fuel, clad, mod])

    r1 = openmc.ZCylinder(r=0.4096)
    r2 = openmc.ZCylinder(r=0.475)
    pitch = 1.26
    box = openmc.model.RectangularPrism(pitch, pitch, boundary_type='reflective')
    zl = openmc.ZPlane(-10, boundary_type='reflective')
    zr = openmc.ZPlane(10, boundary_type='reflective')
    c1 = openmc.Cell(cell_id=1, fill=fuel, region=-r1 & +zl & -zr)
    c2 = openmc.Cell(cell_id=2, fill=clad, region=+r1 & -r2 & +zl & -zr)
    c3 = openmc.Cell(cell_id=3, fill=mod, region=+r2 & -box & +zl & -zr)
    geom = openmc.Geometry([c1, c2, c3])

    s = openmc.Settings()
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box((-0.4, -0.4, -10), (0.4, 0.4, 10)),
        constraints={'fissionable': True})
    s.output = {'tallies': False}
    tallies = openmc.Tallies()
    if mode == 'eigen_ic':
        s.run_mode = 'eigenvalue'
        s.particles = 50000
        s.batches = 150
        s.inactive = 30
        s.ifp_n_generation = 10
        s.dynamic = {'particles': 200000, 'precursors': 200000}
        t = openmc.Tally(name='ifp')
        t.scores = ['ifp-time-numerator', 'ifp-beta-numerator',
                    'ifp-denominator']
        tb = openmc.Tally(name='ifp-groups')
        tb.filters = [openmc.DelayedGroupFilter(list(range(1, 7)))]
        tb.scores = ['ifp-beta-numerator']
        tl = openmc.Tally(name='lambda')
        tl.filters = [openmc.DelayedGroupFilter(list(range(1, 7)))]
        tl.scores = ['delayed-nu-fission', 'decay-rate']
        tallies += [t, tb, tl]
    elif mode == 'eigen':
        s.run_mode = 'eigenvalue'
        s.particles = 100000
        s.batches = 230
        s.inactive = 30
    else:
        s.run_mode = 'fixed source'
        s.particles = N
        s.batches = REPLICAS
        s.dynamic = {'times': TIMES, 'particles': N, 'precursors': N,
                     'initial_condition': ic}
    return openmc.Model(geom, mats, s, tallies)


def run_openmc(d):
    t = time.time()
    subprocess.run(['openmc', '-s', str(THREADS)], cwd=d, check=True,
                   stdout=open(os.path.join(d, 'out.txt'), 'w'))
    return time.time() - t


def transient(case):
    ppm = CASES[case]
    mat = openmc.lib.materials[3]

    def before_step(step, t0, t1):
        if step == 0:
            nucs = list(mat.nuclides)
            dens = list(mat.densities)
            names, vals = boron_densities(ppm)
            for n, v in zip(names, vals):
                dens[nucs.index(n)] = v
            mat.set_densities(nucs, dens)

    def before_replica(r):
        nucs = list(mat.nuclides)
        dens = list(mat.densities)
        names, vals = boron_densities(PPM0)
        for n, v in zip(names, vals):
            dens[nucs.index(n)] = v
        mat.set_densities(nucs, dens)

    return openmc.lib.run_dynamic(before_step=before_step,
                                  before_replica=before_replica)


def main():
    os.makedirs(WORK, exist_ok=True)
    os.chdir(WORK)
    summary = {'replicas': REPLICAS, 'N': N, 'times': TIMES.tolist()}

    # 1. eigenvalue: IC + kinetics parameters
    os.makedirs('eigen_ic', exist_ok=True)
    if not os.path.exists('eigen_ic/initial_condition.h5'):
        build_model('eigen_ic').export_to_model_xml('eigen_ic/model.xml')
        summary['eigen_ic_wall_s'] = run_openmc('eigen_ic')
    sp = openmc.StatePoint('eigen_ic/statepoint.150.h5')
    k0 = sp.keff
    t = sp.get_tally(name='ifp')
    num_t = t.get_values(scores=['ifp-time-numerator']).ravel()[0]
    num_b = t.get_values(scores=['ifp-beta-numerator']).ravel()[0]
    den = t.get_values(scores=['ifp-denominator']).ravel()[0]
    Lambda = num_t / (den * k0.n)
    beta = num_b / den
    tb = sp.get_tally(name='ifp-groups')
    beta_i = tb.get_values(scores=['ifp-beta-numerator']).ravel() / den
    tl = sp.get_tally(name='lambda')
    dnf = tl.get_values(scores=['delayed-nu-fission']).ravel()
    dr = tl.get_values(scores=['decay-rate']).ravel()
    lam_i = dr / dnf
    summary.update({'k0': [k0.n, k0.s], 'Lambda_eff': Lambda,
                    'beta_eff': beta, 'beta_i': beta_i.tolist(),
                    'lambda_i': lam_i.tolist()})
    print('k0', k0, 'Lambda', Lambda, 'beta', beta, beta_i.sum(), lam_i)

    # 2. static reactivities
    summary['cases'] = {}
    for case, ppm in CASES.items():
        d = f'eigen_{case}'
        os.makedirs(d, exist_ok=True)
        if not os.path.exists(f'{d}/statepoint.230.h5'):
            build_model('eigen', ppm).export_to_model_xml(f'{d}/model.xml')
            run_openmc(d)
        k1 = openmc.StatePoint(f'{d}/statepoint.230.h5').keff
        rho = 1 / k0.n - 1 / k1.n
        srho = np.hypot(k0.s / k0.n ** 2, k1.s / k1.n ** 2)
        summary['cases'][case] = {'ppm': ppm, 'k1': [k1.n, k1.s],
                                  'rho': rho, 'rho_std': srho,
                                  'rho_over_beta': rho / beta}
        print(case, 'k1', k1, 'rho', rho, '+/-', srho, '=', rho / beta, 'beta')

    # 3. transients
    ic = os.path.abspath('eigen_ic/initial_condition.h5')
    for case in CASES:
        d = os.path.join(WORK, f'transient_{case}')
        os.makedirs(d, exist_ok=True)
        build_model('fixed source', ic=ic).export_to_model_xml(
            os.path.join(d, 'model.xml'))
        t0 = time.time()
        subprocess.run([sys.executable, os.path.abspath(__file__),
                        str(REPLICAS), str(N), str(T_END), '--transient', case],
                       cwd=d, check=True,
                       stdout=open(os.path.join(d, 'out.txt'), 'w'))
        wall = time.time() - t0
        res = openmc.lib.DynamicResults.from_hdf5(os.path.join(d, 'dynamic.h5'))
        c = summary['cases'][case]
        rho = c['rho']
        y_end, y_avg = pk.solve(TIMES, lambda s: rho, beta_i, lam_i, Lambda)
        for name, rr in [('rho', rho), ('rho_minus', rho - c['rho_std']),
                         ('rho_plus', rho + c['rho_std'])]:
            ye, ya = pk.solve(TIMES, lambda s: rr, beta_i, lam_i, Lambda)
            c[f'pk_n_avg_{name}'] = ya[:, 0].tolist()
        n_avg, n_avg_s = res.mean_std('neutron_density')
        n_end, n_end_s = res.mean_std('neutron_weight')
        f, fs = res.mean_std('fission_rate')
        f0 = f[0] / n_avg[0]  # fission rate per neutron at start
        c.update({
            't': res.times.tolist(), 't_mid': res.midpoints.tolist(),
            'n_avg_mc': n_avg.tolist(), 'n_avg_std': n_avg_s.tolist(),
            'n_end_mc': n_end.tolist(), 'n_end_std': n_end_s.tolist(),
            'fission_mc': f.tolist(), 'fission_std': fs.tolist(),
            'pk_n_avg': y_avg[:, 0].tolist(), 'pk_n_end': y_end[:, 0].tolist(),
            'z_n_avg': ((n_avg - y_avg[:, 0]) / n_avg_s).tolist(),
            'wall_s': wall,
            'source_particles_per_replica':
                float(res['n_source'].sum(axis=1).mean()),
        })
        c['particles_per_s'] = c['source_particles_per_replica'] * REPLICAS / wall
        print(case, 'z', np.round(c['z_n_avg'], 2), 'wall', wall)

    with open('summary.json', 'w') as fh:
        json.dump(summary, fh, indent=1)
    plot(summary)


def plot(summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    for j, (case, c) in enumerate(summary['cases'].items()):
        t = np.array(c['t_mid']) * 1e3
        ax = axes[j]
        ax.fill_between(t, c['pk_n_avg_rho_minus'], c['pk_n_avg_rho_plus'],
                        color='0.8', label='PK, ρ ± 1σ(ρ)')
        ax.plot(t, c['pk_n_avg'], 'k-', label='PK (IFP β_eff, Λ_eff)')
        ax.errorbar(t, c['n_avg_mc'], yerr=2 * np.array(c['n_avg_std']),
                    fmt='o', ms=3, label='dynamic MC ±2σ')
        ax.set_xlabel('time [ms]')
        ax.set_ylabel('n(t)/n(0) (step average)')
        ax.set_title(f"{case}: ρ = {c['rho']*1e5:.0f} pcm = "
                     f"{c['rho_over_beta']:+.2f} β_eff")
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig('v4_ce_pincell.png', dpi=130)


if __name__ == '__main__':
    if '--transient' in sys.argv:
        case = sys.argv[sys.argv.index('--transient') + 1]
        openmc.lib.init(['-s', str(THREADS)])
        transient(case)
        openmc.lib.finalize()
    else:
        main()
