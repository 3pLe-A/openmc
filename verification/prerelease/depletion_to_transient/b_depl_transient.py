# %% [markdown]
# # Pre-release test B: depletion -> eigenvalue -> transient
#
# Continuous-energy PWR pin cell (ENDF/B-VIII.0), depleted with
# `CoupledOperator` to 35 MWd/kgHM, exported with
# `Results.export_to_materials`, then used as the initial state of a dynamic
# Monte Carlo transient.
#
# **Steps** (each stage is skipped if its output already exists, so the
# notebook can be re-run after an interruption):
#
# 1. `deplete`   - CECM depletion, full ENDF/B-VIII.0 chain (PWR yields)
# 2. `export`    - burned fuel -> materials; nuclide bookkeeping
# 3. `kinetics`  - IFP eigenvalue runs for burned fuel (also writes
#                  `initial_condition.h5`) and for fresh fuel
# 4. `boron`     - boron worth, then precise k1 runs for ~+0.3 and -0.5 beta
# 5. `transient` - null transient, +rho, -rho (dynamic MC, openmc.lib)
# 6. `missing`   - burned IC with a fresh-fuel model (nuclides absent)
# 7. `analyze`   - point kinetics with burned and with fresh kinetics data
#
# **User steps:** activate the `openmc-td` env, set `OPENMC_CROSS_SECTIONS`
# to ENDF/B-VIII.0, set `CHAIN` below, run the cells (or
# `python b_depl_transient.py all`). Wall time on 24 threads: about 3-4 h
# (depletion ~1.5 h; burned fuel with ~550 nuclides transports ~10x slower
# than the fresh pin).
#
# **Expected results** (written before the runs): burned-fuel beta_eff
# clearly below fresh (Pu-239 has beta ~ 0.0021 vs U-235 0.0065: expect
# ~0.0052-0.0056 at 35 MWd/kg vs ~0.0069 fresh). *Measured: 0.00457 +-
# 0.00006 burned vs 0.00687 fresh - lower than this estimate, see
# PRERELEASE_TESTS.md.* null transient flat within statistics and the uncertainty
# of k0; the +/- steps follow PK built with *burned* parameters, and
# visibly not PK with the fresh beta_eff (prompt jump beta/(beta-rho)).
#
# Reactivity and generation time follow the dynamic-mode convention:
# rho_dyn = 1 - k0/k1, Lambda_dyn = k0 * Lambda_IFP.

# %%
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone

import numpy as np
import openmc
import openmc.deplete
import openmc.lib

HERE = os.path.dirname(os.path.abspath(__file__)) if '__file__' in dir() \
    else os.getcwd()
sys.path.insert(0, os.path.expandvars('$OPENMC_TD_ROOT/basic'))
import pk  # exact matrix-exponential point kinetics (verification/pk.py)

XS = os.path.expandvars('$OPENMC_DATA/endfb-viii.0-hdf5/cross_sections.xml')
CHAIN = os.path.expandvars('$OPENMC_DATA/chains/chain_endfb80_pwr.xml')
os.environ['OPENMC_CROSS_SECTIONS'] = XS
openmc.config['cross_sections'] = XS
openmc.config['chain_file'] = CHAIN
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))

PPM0 = 1000.0
POWER_DENSITY = 38.0                       # W/gHM
STEPS_MWDKG = [0.1, 0.4, 0.5, 1.0, 1.5, 1.5, 2.5, 2.5, 5, 5, 5, 5, 5]
RHO_TARGETS = {'plus': 0.3, 'minus': -0.5}  # in units of burned beta_eff
# Burned fuel (551 nuclides) transports ~15x slower than the fresh pin
# (~1.3e4 particles/s with IFP on 24 threads), so the transients are
# reduced to N = 2000, 6 replicas, 20 ms (per-step error ~3 %).
REPLICAS = 6
N = 2000
TIMES = np.unique(np.concatenate([np.linspace(0, 0.005, 11),
                                  np.linspace(0.005, 0.02, 7)]))
TL = os.path.join(HERE, 'timeline.json')
DIRECT_NUCLIDES = ['U234', 'U235', 'U236', 'U238', 'Np237', 'Pu238', 'Pu239',
                   'Pu240', 'Pu241', 'Pu242', 'Am241', 'Xe135', 'Sm149']


def stamp(stage, event, **kw):
    """Record UTC timestamps of every stage (also failures)."""
    tl = json.load(open(TL)) if os.path.exists(TL) else []
    tl.append(dict(stage=stage, event=event,
                   utc=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
                   **kw))
    json.dump(tl, open(TL, 'w'), indent=1)


# %% [markdown]
# ## Model
# Same pin cell as verification case V4 (UO2 3.1 w/o, 10.3 g/cm3, Zr clad,
# borated water 0.74 g/cm3, 1.26 cm pitch, reflective in x, y, z,
# 20 cm high). All materials at 294 K (room-temperature data).

# %%
NA = 0.6022140857


def boron_densities(ppm, rho=0.74):
    nb = ppm * 1e-6 * rho * NA / 10.811
    return ['B10', 'B11'], [0.199 * nb, 0.801 * nb]


def water(ppm):
    m = openmc.Material(name='water', material_id=3)
    n_h2o = 0.74 * NA / 18.0153
    m.add_nuclide('H1', 2 * n_h2o)
    m.add_nuclide('O16', n_h2o)
    for n, v in zip(*boron_densities(ppm)):
        m.add_nuclide(n, v)
    m.set_density('sum')
    m.add_s_alpha_beta('c_H_in_H2O')
    return m


R_FUEL, R_CLAD, PITCH, H = 0.4096, 0.475, 1.26, 20.0
V_FUEL = np.pi * R_FUEL**2 * H


def fresh_fuel():
    f = openmc.Material(name='fuel', material_id=1)
    f.add_element('U', 1.0, enrichment=3.1)
    f.add_element('O', 2.0)
    f.set_density('g/cm3', 10.3)
    f.volume = V_FUEL
    f.depletable = True
    return f


def build_model(fuel, ppm=PPM0):
    clad = openmc.Material(name='clad', material_id=2)
    clad.add_element('Zr', 1.0)
    clad.set_density('g/cm3', 6.55)
    mats = openmc.Materials([fuel, clad, water(ppm)])
    mats.cross_sections = XS
    r1 = openmc.ZCylinder(r=R_FUEL)
    r2 = openmc.ZCylinder(r=R_CLAD)
    box = openmc.model.RectangularPrism(PITCH, PITCH, boundary_type='reflective')
    zl = openmc.ZPlane(-H / 2, boundary_type='reflective')
    zr = openmc.ZPlane(H / 2, boundary_type='reflective')
    cells = [openmc.Cell(cell_id=1, fill=fuel, region=-r1 & +zl & -zr),
             openmc.Cell(cell_id=2, fill=clad, region=+r1 & -r2 & +zl & -zr),
             openmc.Cell(cell_id=3, fill=mats[2], region=+r2 & -box & +zl & -zr)]
    s = openmc.Settings()
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box((-0.4, -0.4, -H / 2), (0.4, 0.4, H / 2)),
        constraints={'fissionable': True})
    s.output = {'tallies': False}
    return openmc.Model(openmc.Geometry(cells), mats, s)


def run_openmc(d, args=()):
    t = time.time()
    r = subprocess.run(['openmc', '-s', str(THREADS), *args], cwd=d,
                       stdout=open(os.path.join(d, 'out.txt'), 'w'),
                       stderr=subprocess.STDOUT)
    return time.time() - t, r.returncode


# %% [markdown]
# ## 1. Depletion
# CECM predictor-corrector, constant power density 38 W/gHM,
# `normalization_mode='fission-q'` (default). Chain: full ENDF/B-VIII.0
# chain with PWR-spectrum fission yields (`chain_endfb80_pwr.xml`, 3820
# nuclides) - the simplified CASL chain was not available locally.
# Reaction rates: `reaction_rate_mode='flux'` with the SHEM-361 group
# structure, plus direct tallies of fission and (n,gamma) for the actinides,
# Xe-135 and Sm-149 (approximation: the collapse uses an infinite-dilution
# group average for the other nuclides).

# %%
def stage_deplete():
    d = os.path.join(HERE, 'deplete')
    os.makedirs(d, exist_ok=True)
    if os.path.exists(os.path.join(d, 'depletion_results.h5')):
        return
    stamp('deplete', 'start')
    os.chdir(d)
    model = build_model(fresh_fuel())
    model.settings.particles = 20000
    model.settings.batches = 120
    model.settings.inactive = 20
    # Hybrid reaction rates: one SHEM-361 flux spectrum per material is
    # collapsed with the pointwise cross sections for all nuclides; the
    # important nuclides/reactions are tallied directly. Direct tallies for
    # all ~550 transport nuclides ran at ~4e3 histories/s (first attempt,
    # aborted), the hybrid mode is far cheaper.
    op = openmc.deplete.CoupledOperator(
        model, chain_file=CHAIN, reaction_rate_mode='flux',
        reaction_rate_opts={
            'energies': openmc.mgxs.GROUP_STRUCTURES['SHEM-361'],
            'reactions': ['fission', '(n,gamma)'],
            'nuclides': DIRECT_NUCLIDES})
    integ = openmc.deplete.CECMIntegrator(
        op, STEPS_MWDKG, power_density=POWER_DENSITY, timestep_units='MWd/kg')
    t = time.time()
    integ.integrate()
    os.chdir(HERE)
    stamp('deplete', 'end', wall_s=time.time() - t)


# %% [markdown]
# ## 2. Export of the burned fuel
# `Results.export_to_materials(-1)` keeps only nuclides that have transport
# data. Nuclides produced by depletion without cross sections are listed
# here with their share of the atom density.

# %%
def stage_export():
    out = os.path.join(HERE, 'export.json')
    if os.path.exists(out):
        return json.load(open(out))
    stamp('export', 'start')
    res = openmc.deplete.Results(os.path.join(HERE, 'deplete',
                                              'depletion_results.h5'))
    lib = openmc.data.DataLibrary.from_xml(XS)
    with_data = {m for l in lib.libraries if l['type'] == 'neutron'
                 for m in l['materials']}
    # export_to_materials always reads a materials.xml for the base
    # materials (ids, names, S(a,b)); write the model's own
    base = os.path.join(HERE, 'base_materials.xml')
    build_model(fresh_fuel()).materials.export_to_xml(base)
    mats = res.export_to_materials(-1, nuc_with_data=sorted(with_data), path=base)
    fuel = [m for m in mats if m.id == 1][0]
    # all nuclides tracked by depletion in the fuel at the last step
    names = list(res[-1].index_nuc.keys())
    last = res[-1]
    imat = last.index_mat['1']
    conc = np.array([last.data[imat, last.index_nuc[n]] for n in names])  # atoms (final state)
    no_data = [n for n, c in zip(names, conc) if n not in with_data and c > 0]
    frac_no_data = sum(c for n, c in zip(names, conc) if n in no_data) / conc.sum()
    # heavy-metal mass and burnup from the depletion time and power
    t, _ = res.get_keff()
    days = res.get_times('d')
    fresh = fresh_fuel()
    hm_g = sum(fresh.get_mass(n) for n in fresh.get_nuclides()
               if openmc.data.zam(n)[0] >= 90)
    bu = POWER_DENSITY * days[-1] / 1000.0          # MWd/kg = W/g * d / 1000
    tk, k = res.get_keff()
    xe = [res.get_atoms('1', 'Xe135')[1][-1] / V_FUEL * 1e-24]
    info = {
        'chain': CHAIN, 'chain_nuclides': len(openmc.deplete.Chain.from_xml(CHAIN).nuclides),
        'nuclides_tracked': len(names),
        'nuclides_in_exported_fuel': len(fuel.get_nuclides()),
        'nuclides_without_xs_nonzero': len(no_data),
        'atom_fraction_without_xs': frac_no_data,
        'top_without_xs': sorted(no_data, key=lambda n: -conc[names.index(n)])[:15],
        'hm_mass_g': hm_g, 'days': days.tolist(), 'burnup_MWd_kg': bu,
        'keff_depletion': k.tolist(),
        'Xe135_atom_b_cm_end': xe[0],
    }
    fuel.volume = V_FUEL
    mats.export_to_xml(os.path.join(HERE, 'burned_materials.xml'))
    json.dump(info, open(out, 'w'), indent=1)
    stamp('export', 'end')
    return info


def burned_fuel():
    mats = openmc.Materials.from_xml(os.path.join(HERE, 'burned_materials.xml'))
    f = [m for m in mats if m.id == 1][0]
    f.volume = V_FUEL
    return f


# %% [markdown]
# ## 3. Kinetics parameters (IFP) and initial condition
# Large run for the burned state: k0 stored in `initial_condition.h5` is the
# normalization of the transient, so its uncertainty acts as a reactivity
# uncertainty of the null transient.

# %%
def kin_model(fuel, particles, batches, inactive, ic=False):
    m = build_model(fuel)
    s = m.settings
    s.run_mode = 'eigenvalue'
    s.particles, s.batches, s.inactive = particles, batches, inactive
    s.ifp_n_generation = 10
    if ic:
        s.dynamic = {'particles': 200000, 'precursors': 200000}
    dg = openmc.DelayedGroupFilter(list(range(1, 9)))
    t = openmc.Tally(name='ifp')
    t.scores = ['ifp-time-numerator', 'ifp-beta-numerator', 'ifp-denominator']
    tb = openmc.Tally(name='ifp-groups')
    tb.filters = [dg]
    tb.scores = ['ifp-beta-numerator']
    tl = openmc.Tally(name='lambda')
    tl.filters = [dg]
    tl.scores = ['delayed-nu-fission', 'decay-rate']
    # analog: a track-length material total of these scores evaluates the
    # delayed data of all ~550 nuclides on every track and made the active
    # batches ~13x slower than the inactive ones in the burned fuel
    tl.estimator = 'analog'
    m.tallies = openmc.Tallies([t, tb, tl])
    return m


def kinetics(d):
    import glob
    sp = openmc.StatePoint(sorted(glob.glob(os.path.join(d, 'statepoint.*.h5')))[-1])
    k0 = sp.keff
    t = sp.get_tally(name='ifp')
    g = lambda sc, tt=t: (tt.get_values(scores=[sc]).ravel(),
                          tt.get_values(scores=[sc], value='std_dev').ravel())
    (nt, snt), (nb, snb), (de, sde) = [
        (a[0], b[0]) for a, b in (g('ifp-time-numerator'),
                                  g('ifp-beta-numerator'),
                                  g('ifp-denominator'))]
    tb = sp.get_tally(name='ifp-groups')
    bi = tb.get_values(scores=['ifp-beta-numerator']).ravel() / de
    tl = sp.get_tally(name='lambda')
    dnf = tl.get_values(scores=['delayed-nu-fission']).ravel()
    dr = tl.get_values(scores=['decay-rate']).ravel()
    used = dnf > 0
    beta = nb / de
    Ld = nt / de                      # Lambda_dyn = k0 * Lambda_IFP
    return {
        'k0': [k0.n, k0.s], 'beta_eff': beta,
        'beta_eff_std': beta * np.hypot(snb / nb, sde / de),
        'Lambda_dyn': Ld, 'Lambda_dyn_std': Ld * np.hypot(snt / nt, sde / de),
        'Lambda_IFP': Ld / k0.n,
        'beta_i': bi[used].tolist(), 'lambda_i': (dr[used] / dnf[used]).tolist(),
        'n_groups': int(used.sum()),
    }


def stage_kinetics():
    out = os.path.join(HERE, 'kinetics.json')
    if os.path.exists(out):
        return json.load(open(out))
    res = {}
    for name, fuel, (p, b, i) in [
            ('burned', burned_fuel(), (100000, 250, 50)),
            ('fresh', fresh_fuel(), (100000, 300, 50))]:
        d = os.path.join(HERE, f'kin_{name}')
        os.makedirs(d, exist_ok=True)
        if os.path.exists(os.path.join(d, f'statepoint.{b}.h5')):
            wall = None        # finished by an earlier launch (see timeline)
        else:
            stamp(f'kinetics_{name}', 'start', particles=p, batches=b,
                  inactive=i)
            kin_model(fuel, p, b, i, ic=(name == 'burned')).export_to_model_xml(
                os.path.join(d, 'model.xml'))
            wall, rc = run_openmc(d)
            stamp(f'kinetics_{name}', 'end', wall_s=wall, returncode=rc)
        res[name] = kinetics(d)
        res[name]['wall_s'] = wall
    json.dump(res, open(out, 'w'), indent=1)
    return res


# %% [markdown]
# ## 4. Boron worth and the two perturbed states
# A coarse +/-50 ppm pair gives the worth; the ppm changes for rho_dyn =
# +0.3 and -0.5 beta_eff(burned) are then interpolated and the k1 of those
# states computed precisely. Only the k1 values enter the comparison.

# %%
def k_run(d, fuel, ppm, particles, batches, inactive):
    sp_name = os.path.join(d, f'statepoint.{batches}.h5')
    if not os.path.exists(sp_name):
        os.makedirs(d, exist_ok=True)
        m = build_model(fuel, ppm)
        m.settings.particles = particles
        m.settings.batches = batches
        m.settings.inactive = inactive
        m.export_to_model_xml(os.path.join(d, 'model.xml'))
        stamp(os.path.basename(d), 'start', ppm=ppm)
        wall, rc = run_openmc(d)
        stamp(os.path.basename(d), 'end', wall_s=wall, returncode=rc)
    k = openmc.StatePoint(sp_name).keff
    return [k.n, k.s]


def stage_boron(kin):
    out = os.path.join(HERE, 'boron.json')
    if os.path.exists(out):
        return json.load(open(out))
    fuel = burned_fuel()
    k0 = kin['burned']['k0'][0]
    beta = kin['burned']['beta_eff']
    kp = k_run(os.path.join(HERE, 'k_worth_m50'), fuel, PPM0 - 50, 30000, 100, 20)
    km = k_run(os.path.join(HERE, 'k_worth_p50'), fuel, PPM0 + 50, 30000, 100, 20)
    rho = lambda k: 1 - k0 / k
    worth = (rho(km[0]) - rho(kp[0])) / 100.0    # per ppm (negative)
    res = {'worth_per_ppm_dyn': worth, 'k_m50': kp, 'k_p50': km, 'cases': {}}
    for case, target in RHO_TARGETS.items():
        dppm = round(target * beta / worth, 1)
        ppm = PPM0 + dppm
        k1 = k_run(os.path.join(HERE, f'k_{case}'), fuel, ppm, 100000, 220, 40)
        r = 1 - k0 / k1[0]
        sr = np.hypot(kin['burned']['k0'][1] / k1[0], k0 * k1[1] / k1[0]**2)
        res['cases'][case] = {'ppm': ppm, 'k1': k1, 'rho': r, 'rho_std': sr,
                              'rho_over_beta_burned': r / beta,
                              'rho_over_beta_fresh': r / kin['fresh']['beta_eff']}
    json.dump(res, open(out, 'w'), indent=1)
    return res


# %% [markdown]
# ## 5. Transients
# Each case runs in its own process with `openmc.lib.run_dynamic`; the
# boron density of the water is changed in `before_step` at step 0 and
# reset in `before_replica`.

# %%
def transient_child(ppm):
    mat = openmc.lib.materials[3]

    def set_ppm(p):
        nucs = list(mat.nuclides)
        dens = list(mat.densities)
        for n, v in zip(*boron_densities(p)):
            dens[nucs.index(n)] = v
        mat.set_densities(nucs, dens)

    openmc.lib.run_dynamic(
        before_step=lambda s, t0, t1: set_ppm(ppm) if s == 0 else None,
        before_replica=lambda r: set_ppm(PPM0))


def transient_model(fuel, ic):
    m = build_model(fuel)
    s = m.settings
    s.run_mode = 'fixed source'
    s.particles = N
    s.batches = REPLICAS
    s.dynamic = {'times': TIMES, 'particles': N, 'precursors': N,
                 'initial_condition': ic}
    return m


def stage_transients(boron):
    ic = os.path.join(HERE, 'kin_burned', 'initial_condition.h5')
    cases = {'null': PPM0, **{c: v['ppm'] for c, v in boron['cases'].items()}}
    walls = {}
    for case, ppm in cases.items():
        d = os.path.join(HERE, f'transient_{case}')
        if os.path.exists(os.path.join(d, 'dynamic.h5')):
            continue
        os.makedirs(d, exist_ok=True)
        transient_model(burned_fuel(), ic).export_to_model_xml(
            os.path.join(d, 'model.xml'))
        stamp(f'transient_{case}', 'start', ppm=ppm)
        t = time.time()
        r = subprocess.run([sys.executable, os.path.abspath(__file__),
                            'child', str(ppm)], cwd=d,
                           stdout=open(os.path.join(d, 'out.txt'), 'w'),
                           stderr=subprocess.STDOUT)
        walls[case] = time.time() - t
        stamp(f'transient_{case}', 'end', wall_s=walls[case],
              returncode=r.returncode)


# %% [markdown]
# ## 6. Initial condition with nuclides absent from the model
# The burned IC holds precursors of Pu-239, Pu-241, ... A fresh-fuel model
# does not contain them: the run must stop with a clear message (not crash
# or silently mis-assign the delayed data).

# %%
def stage_missing():
    d = os.path.join(HERE, 'missing_nuclide')
    out = os.path.join(d, 'result.json')
    if os.path.exists(out):
        return json.load(open(out))
    os.makedirs(d, exist_ok=True)
    ic = os.path.join(HERE, 'kin_burned', 'initial_condition.h5')
    m = transient_model(fresh_fuel(), ic)
    m.settings.batches = 1
    m.settings.dynamic = dict(m.settings.dynamic, times=TIMES[:2])
    m.export_to_model_xml(os.path.join(d, 'model.xml'))
    stamp('missing_nuclide', 'start')
    wall, rc = run_openmc(d)
    txt = open(os.path.join(d, 'out.txt')).read()
    err = [l.strip() for l in txt.splitlines() if 'ERROR' in l]
    res = {'returncode': rc, 'error_lines': err, 'wall_s': wall}
    stamp('missing_nuclide', 'end', returncode=rc)
    json.dump(res, open(out, 'w'), indent=1)
    return res


# %% [markdown]
# ## 7. Comparison with point kinetics
# PK uses the burned-fuel beta_i, lambda_i (effective, from decay-rate /
# delayed-nu-fission tallies) and Lambda_dyn; a second PK curve uses the
# fresh-fuel kinetics data with the same rho_dyn. z = (MC - PK)/sigma_MC.

# %%
def rho_fit(kin, boron):
    """Reactivity of the perturbed states from a weighted straight-line fit
    k(ppm) through all independent eigenvalue runs (1000 ppm IC run,
    +/-50 ppm worth runs, the two precise k1 runs). Boron worth is linear
    over +/-50 ppm to well below these uncertainties. Returns
    {case: (rho, std)} with the covariance of the fit propagated."""
    pts = [(PPM0, *kin['burned']['k0']), (PPM0 - 50, *boron['k_m50']),
           (PPM0 + 50, *boron['k_p50'])]
    pts += [(c['ppm'], *c['k1']) for c in boron['cases'].values()]
    x = np.array([p[0] for p in pts]) - PPM0
    y = np.array([p[1] for p in pts])
    w = 1 / np.array([p[2] for p in pts])**2
    A = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    a, b_ = cov @ (A.T @ (w * y))
    chi2 = float(np.sum(w * (y - a - b_ * x)**2))
    out = {'chi2': chi2, 'dof': len(x) - 2, 'k_fit_1000': [a, np.sqrt(cov[0, 0])],
           'dk_dppm': [b_, np.sqrt(cov[1, 1])]}
    # The transient divides nu by k0_used = keff stored in the IC file (an
    # exact number for the transient). The reactivity it feels in a state
    # is rho = 1 - k0_used / k_true(ppm), with k_true estimated by the fit.
    # For the unperturbed state this is not exactly 0, because k0_used is
    # itself a Monte Carlo estimate.
    k0u = kin['burned']['k0'][0]
    for case, ppm in [('null', PPM0)] + [(c, v['ppm']) for c, v in
                                         boron['cases'].items()]:
        dx = ppm - PPM0
        k1 = a + b_ * dx
        g = np.array([1.0, dx]) * k0u / k1**2      # d rho / d(a, b)
        out[case] = (float(1 - k0u / k1), float(np.sqrt(g @ cov @ g)))
    return out


def stage_analyze(kin, boron):
    from openmc.lib.dynamic import DynamicResults
    rep = {'kinetics': kin, 'boron': boron, 'cases': {}}
    fit = rho_fit(kin, boron)
    rep['rho_fit'] = fit
    kb, kf = kin['burned'], kin['fresh']
    for case in ['null'] + list(boron['cases']):
        d = os.path.join(HERE, f'transient_{case}')
        res = DynamicResults.from_hdf5(os.path.join(d, 'dynamic.h5'))
        n, ns = res.mean_std('neutron_density')
        # primary: straight-line fit through all k runs; the direct
        # two-point value 1 - k0/k1 is kept as a cross-check
        rho, srho = fit[case]
        out = {'t_mid': res.midpoints.tolist(), 'n_mc': n.tolist(),
               'n_std': ns.tolist(), 'rho': rho, 'rho_std': srho}
        if case != 'null':
            out['rho_direct'] = boron['cases'][case]['rho']
            out['rho_direct_std'] = boron['cases'][case]['rho_std']
        for lab, k in (('burned', kb), ('fresh', kf)):
            pkf = lambda r: pk.solve(TIMES, lambda s: r, k['beta_i'],
                                     k['lambda_i'], k['Lambda_dyn'])[1][:, 0]
            y = pkf(rho)
            out[f'pk_{lab}'] = y.tolist()
            out[f'pk_{lab}_lo'] = pkf(rho - srho).tolist()
            out[f'pk_{lab}_hi'] = pkf(rho + srho).tolist()
            z = (n - y) / ns
            # z including the rho uncertainty (half-width of the PK band)
            band = 0.5 * np.abs(np.array(out[f'pk_{lab}_hi']) -
                                np.array(out[f'pk_{lab}_lo']))
            zt = (n - y) / np.hypot(ns, band)
            out[f'z_{lab}'] = z.tolist()
            out[f'rms_z_{lab}'] = float(np.sqrt(np.mean(z**2)))
            out[f'rms_z_total_{lab}'] = float(np.sqrt(np.mean(zt**2)))
            # prompt-jump plateau: average of the last 5 steps
            out[f'plateau_pk_{lab}'] = float(np.mean(y[-5:]))
        # plateau averaged within each replica, error from the replica
        # spread (the steps are correlated; summing per-step variances as
        # if independent underestimated the error by 1.2-1.8x)
        pr = res['neutron_density'][:, -5:].mean(axis=1)
        out['plateau_mc'] = float(pr.mean())
        out['plateau_mc_std'] = float(pr.std(ddof=1) / np.sqrt(len(pr)))
        out['plateau_mc_std_naive'] = float(np.sqrt(np.sum(ns[-5:]**2)) / 5)
        for lab, k in (('burned', kb), ('fresh', kf)):
            plat = lambda r: float(np.mean(pk.solve(
                TIMES, lambda s: r, k['beta_i'], k['lambda_i'],
                k['Lambda_dyn'])[1][-5:, 0]))
            sy = abs(plat(rho + srho) - plat(rho - srho)) / 2
            out[f'plateau_pk_{lab}_rho_std'] = sy
            out[f'plateau_z_{lab}_incl_rho'] = float(
                (out['plateau_mc'] - out[f'plateau_pk_{lab}']) /
                np.hypot(out['plateau_mc_std'], sy))
        rep['cases'][case] = out
    json.dump(rep, open(os.path.join(HERE, 'results_B.json'), 'w'), indent=1)
    plot(rep)
    return rep


def plot(rep):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cases = list(rep['cases'])
    fig, axes = plt.subplots(1, len(cases), figsize=(5.2 * len(cases), 4.3))
    for ax, case in zip(axes, cases):
        c = rep['cases'][case]
        t = np.array(c['t_mid']) * 1e3
        ax.fill_between(t, c['pk_burned_lo'], c['pk_burned_hi'], color='0.85',
                        label='PK burned, ρ±1σ')
        ax.plot(t, c['pk_burned'], 'k-', label='PK, burned β_eff, Λ')
        ax.plot(t, c['pk_fresh'], 'C3--', label='PK, fresh β_eff, Λ')
        ax.errorbar(t, c['n_mc'], yerr=2 * np.array(c['n_std']), fmt='o',
                    ms=3, label='dynamic MC ±2σ')
        bb = rep['kinetics']['burned']['beta_eff']
        ax.set_title(f"{case}: ρ_dyn = {c['rho']*1e5:+.0f} ± "
                     f"{c['rho_std']*1e5:.0f} pcm ({c['rho']/bb:+.2f} β_burned)",
                     fontsize=9)
        ax.set_xlabel('time [ms]')
        ax.set_ylabel('n(t)/n(0), step average')
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'B_transients.png'), dpi=130)


# %%
if __name__ == '__main__' and len(sys.argv) > 1 and 'ipykernel' not in sys.modules:
    if sys.argv[1] == 'child':
        openmc.lib.init(['-s', str(THREADS)])
        transient_child(float(sys.argv[2]))
        openmc.lib.finalize()
        sys.exit(0)
    what = sys.argv[1]
    os.chdir(HERE)
    try:
        if what in ('all', 'deplete'):
            stage_deplete()
        if what in ('all', 'export', 'kinetics', 'boron', 'transient'):
            info = stage_export()
        if what in ('all', 'kinetics', 'boron', 'transient'):
            kin = stage_kinetics()
        if what in ('all', 'boron', 'transient'):
            bor = stage_boron(kin)
        if what in ('all', 'transient'):
            stage_transients(bor)
            stage_missing()
        if what in ('all', 'analyze'):
            kin = json.load(open('kinetics.json'))
            bor = json.load(open('boron.json'))
            stage_analyze(kin, bor)
    except Exception as e:
        stamp(what, 'FAILED', error=repr(e))
        raise
