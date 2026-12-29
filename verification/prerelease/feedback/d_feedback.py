# %% [markdown]
# # Pre-release test D: two-way coupling of dynamic MC with a separate
# # heat-conduction program
#
# OpenMC (dynamic MC, `openmc.lib.run_dynamic`) and a thermal program run as
# two processes and exchange scalars through files (`exchange.py`):
#
# * `after_step`: step-averaged fission rate of the replica -> linear power
#   q(t) = q0 * F(t)/F0 -> thermal program advances its stored state over the
#   same interval;
# * `before_step`: volume-averaged fuel temperature returned by the thermal
#   program -> `openmc.lib.cells[1].set_temperature` (temperature method
#   `interpolation` between the ENDF/B-VIII.0 temperatures 250/294/600/900/
#   1200/2500 K; no windowed-multipole data available);
# * `before_replica`: thermal program reset to the steady state at q0,
#   boron and fuel temperature reset.
#
# Only rank 0 talks to the thermal program; the temperature is broadcast
# (MPI-safe; the runs here use 1 rank x 24 threads).
#
# **Case (chosen so that Doppler feedback is visible above statistics):**
# fresh UO2 pin cell, 200 W/cm, boron dilution step rho_ext ~ +0.7 beta_eff,
# 0-50 ms, fuel heat capacity scaled by 0.2 (same in every thermal model).
# With the nominal heat capacity the feedback changes n(50 ms) by only ~9 %.
#
# **Verifications**
# 1. thermal program driven with fixed power reproduces the analytic steady
#    profile (and the FD reference transient);
# 2. coupled null transient stays flat;
# 3. coupled feedback transient vs. point kinetics coupled to the same
#    thermal model, with a Doppler coefficient from separate eigenvalue runs;
# 4. feedback off: identical (bitwise) to the uncoupled transient.
#
# **User steps:** start the thermal server in its own env first, e.g.
# `python thermal_server.py xch fd` (or `comsol`), then run this script's
# stages. Expected: (2) flat within ~1-2 %; (3) MC within statistics of the
# PK+thermal curve (n(50 ms) ~2.4 with feedback vs ~3.4 without);
# (4) exact equality.

# %%
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone

import numpy as np
import openmc

HERE = os.path.dirname(os.path.abspath(__file__)) if '__file__' in dir() \
    else os.getcwd()
sys.path.insert(0, HERE)
XS = os.path.expandvars('$OPENMC_DATA/endfb-viii.0-hdf5/cross_sections.xml')
os.environ['OPENMC_CROSS_SECTIONS'] = XS
openmc.config['cross_sections'] = XS
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))
TL = os.path.join(HERE, 'timeline.json')

PPM0 = 1000.0
Q0 = 2.0e4                     # linear power [W/m] = 200 W/cm
RHOCP_SCALE = 0.2
T_CLAD = T_WATER = 565.0
RHO_TARGET = 0.7               # beta_eff units
REPLICAS = 8
N = 8000
TIMES = np.unique(np.concatenate([np.linspace(0, 0.005, 11),
                                  np.linspace(0.005, 0.05, 19)]))


def stamp(stage, event, **kw):
    tl = json.load(open(TL)) if os.path.exists(TL) else []
    tl.append(dict(stage=stage, event=event, utc=datetime.now(
        timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), **kw))
    json.dump(tl, open(TL, 'w'), indent=1)


def tf0():
    import thermal_fd as th
    p = th.Pin(rhocp_scale=RHOCP_SCALE)
    p.steady(Q0)
    return p.fuel_avg()


NA = 0.6022140857


def boron_densities(ppm, rho=0.74):
    nb = ppm * 1e-6 * rho * NA / 10.811
    return ['B10', 'B11'], [0.199 * nb, 0.801 * nb]


def build_model(Tf, ppm=PPM0):
    fuel = openmc.Material(name='fuel', material_id=1)
    fuel.add_element('U', 1.0, enrichment=3.1)
    fuel.add_element('O', 2.0)
    fuel.set_density('g/cm3', 10.3)
    clad = openmc.Material(name='clad', material_id=2)
    clad.add_element('Zr', 1.0)
    clad.set_density('g/cm3', 6.55)
    w = openmc.Material(name='water', material_id=3)
    n_h2o = 0.74 * NA / 18.0153
    w.add_nuclide('H1', 2 * n_h2o)
    w.add_nuclide('O16', n_h2o)
    for n, v in zip(*boron_densities(ppm)):
        w.add_nuclide(n, v)
    w.set_density('sum')
    w.add_s_alpha_beta('c_H_in_H2O')
    mats = openmc.Materials([fuel, clad, w])
    r1 = openmc.ZCylinder(r=0.4096)
    r2 = openmc.ZCylinder(r=0.475)
    box = openmc.model.RectangularPrism(1.26, 1.26, boundary_type='reflective')
    zl = openmc.ZPlane(-10, boundary_type='reflective')
    zr = openmc.ZPlane(10, boundary_type='reflective')
    c1 = openmc.Cell(cell_id=1, fill=fuel, region=-r1 & +zl & -zr)
    c2 = openmc.Cell(cell_id=2, fill=clad, region=+r1 & -r2 & +zl & -zr)
    c3 = openmc.Cell(cell_id=3, fill=w, region=+r2 & -box & +zl & -zr)
    c1.temperature = Tf
    c2.temperature = T_CLAD
    c3.temperature = T_WATER
    s = openmc.Settings()
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box((-0.4, -0.4, -10), (0.4, 0.4, 10)),
        constraints={'fissionable': True})
    s.temperature = {'method': 'interpolation', 'range': (250.0, 2500.0)}
    s.output = {'tallies': False}
    return openmc.Model(openmc.Geometry([c1, c2, c3]), mats, s)


def run_openmc(d):
    t = time.time()
    r = subprocess.run(['openmc', '-s', str(THREADS)], cwd=d,
                       stdout=open(os.path.join(d, 'out.txt'), 'w'),
                       stderr=subprocess.STDOUT)
    return time.time() - t, r.returncode


# %% [markdown]
# ## Eigenvalue runs
# * `ic`: initial condition at Tf0, IFP kinetics parameters, and F0 = fission
#   rate per unit neutron population (fission / inverse-velocity tallies),
#   which converts the transient's fission rate to power.
# * `dop_m150`, `dop_p150`: Tf0 -/+ 150 K for the Doppler coefficient
#   (rho_dyn = 1 - k0/k(T), linear fit through the three points).
# * `boron_w`: worth estimate; `k1`: precise k of the diluted state.

# %%
def eig(name, Tf, ppm, particles, batches, inactive, ic=False):
    d = os.path.join(HERE, name)
    sp = os.path.join(d, f'statepoint.{batches}.h5')
    if not os.path.exists(sp):
        os.makedirs(d, exist_ok=True)
        m = build_model(Tf, ppm)
        s = m.settings
        s.particles, s.batches, s.inactive = particles, batches, inactive
        if ic:
            s.ifp_n_generation = 10
            s.dynamic = {'particles': 200000, 'precursors': 200000}
            dg = openmc.DelayedGroupFilter(list(range(1, 9)))
            t = openmc.Tally(name='ifp')
            t.scores = ['ifp-time-numerator', 'ifp-beta-numerator',
                        'ifp-denominator']
            tb = openmc.Tally(name='ifp-groups')
            tb.filters = [dg]
            tb.scores = ['ifp-beta-numerator']
            tl = openmc.Tally(name='lambda')
            tl.filters = [dg]
            tl.scores = ['delayed-nu-fission', 'decay-rate']
            tf = openmc.Tally(name='F0')
            tf.scores = ['fission', 'inverse-velocity']
            m.tallies = openmc.Tallies([t, tb, tl, tf])
        m.export_to_model_xml(os.path.join(d, 'model.xml'))
        stamp(name, 'start', Tf=Tf, ppm=ppm, particles=particles,
              batches=batches)
        wall, rc = run_openmc(d)
        stamp(name, 'end', wall_s=wall, returncode=rc)
    return openmc.StatePoint(sp)


def stage_eigen():
    out = os.path.join(HERE, 'eigen.json')
    if os.path.exists(out):
        return json.load(open(out))
    T0 = tf0()
    sp = eig('ic', T0, PPM0, 150000, 350, 50, ic=True)
    k0 = sp.keff
    t = sp.get_tally(name='ifp')
    v = lambda tt, sc, val='mean': tt.get_values(scores=[sc], value=val).ravel()
    nt, nb, de = (v(t, s)[0] for s in ('ifp-time-numerator',
                                       'ifp-beta-numerator', 'ifp-denominator'))
    snt, snb, sde = (v(t, s, 'std_dev')[0] for s in (
        'ifp-time-numerator', 'ifp-beta-numerator', 'ifp-denominator'))
    bi = v(sp.get_tally(name='ifp-groups'), 'ifp-beta-numerator') / de
    tl = sp.get_tally(name='lambda')
    dnf, dr = v(tl, 'delayed-nu-fission'), v(tl, 'decay-rate')
    used = (dnf > 0) & (bi > 0)
    tf = sp.get_tally(name='F0')
    fis, iv = v(tf, 'fission')[0], v(tf, 'inverse-velocity')[0]
    sfis, siv = v(tf, 'fission', 'std_dev')[0], v(tf, 'inverse-velocity', 'std_dev')[0]
    res = {'Tf0': T0, 'k0': [k0.n, k0.s], 'beta_eff': nb / de,
           'beta_eff_std': nb / de * np.hypot(snb / nb, sde / de),
           'Lambda_dyn': nt / de, 'Lambda_dyn_std': nt / de * np.hypot(snt / nt, sde / de),
           'beta_i': bi[used].tolist(), 'lambda_i': (dr[used] / dnf[used]).tolist(),
           # fission rate per unit neutron population; k-normalized system:
           # the transient's fission column is per initial neutron weight
           'F0_per_n': fis / iv, 'F0_per_n_rel_std': float(np.hypot(sfis / fis, siv / iv))}
    # Doppler
    ks = {}
    for name, dT in (('dop_m150', -150.0), ('dop_p150', 150.0)):
        ks[dT] = eig(name, T0 + dT, PPM0, 150000, 350, 50).keff
    Ts = np.array([T0 - 150, T0, T0 + 150])
    kk = [ks[-150.0], k0, ks[150.0]]
    rho = np.array([1 - k0.n / k.n for k in kk])
    srho = np.array([np.hypot(k0.s / k.n, k0.n * k.s / k.n**2) for k in kk])
    srho[1] = 0.0
    # slope from the two outer points (independent of k0's own error)
    alpha = (rho[2] - rho[0]) / 300.0
    salpha = np.hypot(srho[2], srho[0]) / 300.0
    curv = rho[2] + rho[0]       # ~0 if linear (k0 errors enter here)
    res.update({'doppler_T': Ts.tolist(), 'doppler_k': [[k.n, k.s] for k in kk],
                'doppler_rho': rho.tolist(), 'doppler_rho_std': srho.tolist(),
                'alpha_D': alpha, 'alpha_D_std': salpha, 'doppler_curvature': curv})
    # boron
    kw = eig('boron_w', T0, PPM0 - 50, 50000, 150, 30).keff
    worth = (1 - k0.n / kw.n) / -50.0
    ppm1 = round(PPM0 + RHO_TARGET * res['beta_eff'] / worth, 1)
    k1 = eig('k1', T0, ppm1, 150000, 350, 50).keff
    res.update({'worth_per_ppm': worth, 'ppm1': ppm1, 'k1': [k1.n, k1.s],
                'rho_ext': 1 - k0.n / k1.n,
                'rho_ext_std': float(np.hypot(k0.s / k1.n, k0.n * k1.s / k1.n**2))})
    json.dump(res, open(out, 'w'), indent=1)
    return res


# %% [markdown]
# ## Coupled transient (child process; one per case)

# %%
def coupled_child(case, xdir, ppm1, F0, feedback, couple=True):
    import openmc.lib
    from openmc.lib.dynamic import dynamic_results, dynamic_state
    try:
        from mpi4py import MPI
        comm = MPI.COMM_WORLD
    except ImportError:
        comm = None
    rank = comm.Get_rank() if comm else 0
    import exchange
    client = exchange.Client(xdir) if (couple and rank == 0) else None
    openmc.lib.init(['-s', str(THREADS)], intracomm=comm)
    fuel = openmc.lib.cells[1]
    water = openmc.lib.materials[3]
    T0 = tf0()
    state = {'T': T0}
    log = []

    def bcast(x):
        return comm.bcast(x, root=0) if comm else x

    def set_ppm(p):
        nucs = list(water.nuclides)
        dens = list(water.densities)
        for n, v in zip(*boron_densities(p)):
            dens[nucs.index(n)] = v
        water.set_densities(nucs, dens)

    def before_replica(r):
        set_ppm(PPM0)
        T = T0
        if client:
            rep = client.request('reset', q_lin=Q0, rhocp_scale=RHOCP_SCALE)
            T = rep['Tf_avg']
            log.append({'replica': r, 'cmd': 'reset', 'Tf': T,
                        'solver_wall_s': rep['solver_wall_s']})
        state['T'] = bcast(T)
        fuel.set_temperature(T0)

    def before_step(step, t0, t1):
        if step == 0 and not case.startswith('null'):
            set_ppm(ppm1)
        if feedback:
            fuel.set_temperature(state['T'])

    def after_step(step, t0, t1):
        res = dynamic_results()
        r, *_ = dynamic_state()
        row = res.data[-1, step]
        F = row[res.columns.index('fission_rate')]
        q = Q0 * F / F0
        T = None
        if client:
            rep = client.request('advance', t0=t0, t1=t1, q_lin=q)
            T = rep['Tf_avg']
            log.append({'replica': len(res.data) - 1, 'step': step, 't0': t0,
                        't1': t1, 'q_lin': q, 'Tf': T,
                        'solver_wall_s': rep['solver_wall_s'],
                        'roundtrip_s': rep['roundtrip_s']})
        state['T'] = bcast(T)

    openmc.lib.run_dynamic(before_step=before_step, after_step=after_step,
                           before_replica=before_replica)
    openmc.lib.finalize()
    if rank == 0:
        json.dump(log, open('coupling_log.json', 'w'), indent=1)


def transient_model(eigen, batches=REPLICAS):
    m = build_model(eigen['Tf0'])
    s = m.settings
    s.run_mode = 'fixed source'
    s.particles = N
    s.batches = batches
    s.dynamic = {'times': TIMES, 'particles': N, 'precursors': N,
                 'initial_condition': os.path.join(HERE, 'ic',
                                                   'initial_condition.h5')}
    return m


def stage_transient(case, eigen, xdir=None, feedback=True, couple=True,
                    batches=REPLICAS):
    d = os.path.join(HERE, f'tr_{case}')
    if os.path.exists(os.path.join(d, 'dynamic.h5')):
        return
    os.makedirs(d, exist_ok=True)
    transient_model(eigen, batches).export_to_model_xml(
        os.path.join(d, 'model.xml'))
    stamp(f'tr_{case}', 'start', feedback=feedback, couple=couple)
    t = time.time()
    args = [sys.executable, os.path.abspath(__file__), 'child', case,
            xdir or '-', str(eigen['ppm1']), str(eigen['F0_per_n']),
            str(int(feedback)), str(int(couple))]
    r = subprocess.run(args, cwd=d, stdout=open(os.path.join(d, 'out.txt'), 'w'),
                       stderr=subprocess.STDOUT)
    stamp(f'tr_{case}', 'end', wall_s=time.time() - t, returncode=r.returncode)


# %% [markdown]
# ## Verification 1: thermal program alone, through the exchange
# reset at q0 -> steady profile vs analytic; then 30 s at 2*q0 with the
# transient's step grid repeated -> new steady state vs analytic; and the
# 0-50 ms response to a power step vs the FD reference (thermal_fd), on the
# same census grid.

# %%
def stage_verify_thermal(xdir, label):
    import exchange
    import thermal_fd as th
    out = os.path.join(HERE, f'verify_thermal_{label}.json')
    if os.path.exists(out):
        return json.load(open(out))
    c = exchange.Client(xdir)
    stamp(f'verify_thermal_{label}', 'start')
    res = {}
    rep = c.request('reset', q_lin=Q0, rhocp_scale=RHOCP_SCALE)
    prof = c.request('profile')
    r, T = np.array(prof['r']), np.array(prof['T'])
    ex = th.analytic_steady(r, Q0)
    res['steady'] = {'Tf_avg': rep['Tf_avg'], 'Tf_avg_exact': th.analytic_fuel_avg(Q0),
                     'max_abs_err_K': float(np.abs(T - ex).max()),
                     'T_center': float(T[np.argmin(r)]),
                     'T_center_exact': float(th.analytic_steady([0.0], Q0)[0]),
                     'reset_wall_s': rep['solver_wall_s']}
    # power step 2*q0 on the transient grid, compared with FD (fine) and
    # with the exact long-time limit
    ref = th.Pin(nf=160, nc=32, rhocp_scale=RHOCP_SCALE)
    ref.steady(Q0)
    walls, Ts, Tr = [], [], []
    for t0, t1 in zip(TIMES[:-1], TIMES[1:]):
        rep = c.request('advance', t0=float(t0), t1=float(t1), q_lin=2 * Q0)
        ref.advance(t1 - t0, 2 * Q0, nsub=200, theta=0.5)
        walls.append(rep['solver_wall_s'])
        Ts.append(rep['Tf_avg'])
        Tr.append(ref.fuel_avg())
    res['step'] = {'t': TIMES[1:].tolist(), 'Tf_server': Ts, 'Tf_fd_fine': Tr,
                   'max_abs_diff_K': float(np.max(np.abs(np.array(Ts) - Tr))),
                   'wall_per_exchange_s': [float(np.median(walls)), float(np.max(walls))]}
    rep = c.request('advance', t0=0.05, t1=60.05, q_lin=2 * Q0)
    prof = c.request('profile')
    r, T = np.array(prof['r']), np.array(prof['T'])
    res['steady_2q'] = {'Tf_avg': rep['Tf_avg'],
                        'Tf_avg_exact': th.analytic_fuel_avg(2 * Q0),
                        'max_abs_err_K': float(np.abs(T - th.analytic_steady(r, 2 * Q0)).max())}
    json.dump(res, open(out, 'w'), indent=1)
    stamp(f'verify_thermal_{label}', 'end')
    return res


# %% [markdown]
# ## Analysis: verifications 2-4 and the coupling time step
# PK + FD thermal model with the measured beta_i, lambda_i, Lambda_dyn,
# rho_ext and alpha_D. The *lagged* PK variant reproduces the explicit
# coupling of the MC driver on the same census grid; the continuous one is
# the converged reference. Their difference is the coupling error; a run of
# the lagged PK on a 2x finer grid shows its convergence.

# %%
def stage_analyze(eigen, label='fd'):
    import pk_feedback as pf
    from openmc.lib.dynamic import DynamicResults
    rep = {'eigen': eigen, 'thermal_backend': label}
    # keep delayed groups that exist (ENDF/B-VIII.0: 6 groups; bins 7-8 of
    # the DelayedGroupFilter are empty and give lambda = 0/denormal)
    gi = [i for i, (bb, ll) in enumerate(zip(eigen['beta_i'], eigen['lambda_i']))
          if bb > 0 and ll > 1e-6]
    b = [eigen['beta_i'][i] for i in gi]
    l = [eigen['lambda_i'][i] for i in gi]
    L = eigen['Lambda_dyn']
    a, sa = eigen['alpha_D'], eigen['alpha_D_std']
    r, sr = eigen['rho_ext'], eigen['rho_ext_std']
    pkr = lambda rho, alpha, lagged=False, times=TIMES, fb=True: pf.run(
        times, rho, alpha, b, l, L, Q0, lagged=lagged, h=2e-5,
        rhocp_scale=RHOCP_SCALE, feedback=fb)
    ref = pkr(r, a)
    lag = pkr(r, a, lagged=True)
    fine = np.unique(np.concatenate([TIMES, 0.5 * (TIMES[1:] + TIMES[:-1])]))
    lag2 = pkr(r, a, lagged=True, times=fine)
    rep['pk'] = {'n_cont': ref['n_avg'].tolist(), 'n_lagged': lag['n_avg'].tolist(),
                 'T_cont': ref['T_end'].tolist(),
                 'coupling_err_max_rel': float(np.max(np.abs(lag['n_avg'] / ref['n_avg'] - 1))),
                 'coupling_err_max_rel_2x_finer': float(np.max(np.abs(
                     lag2['n_avg'].reshape(-1, 2).mean(axis=1) / ref['n_avg'] - 1)))
                 if len(fine) - 1 == 2 * (len(TIMES) - 1) else None,
                 'n_nofb': pkr(r, a, fb=False)['n_avg'].tolist()}
    # PK band from rho_ext and alpha_D uncertainties
    band = [pkr(r + dr, a + da)['n_avg'] for dr in (-sr, sr) for da in (-sa, sa)]
    rep['pk']['band_lo'] = np.min(band, axis=0).tolist()
    rep['pk']['band_hi'] = np.max(band, axis=0).tolist()
    for case in ('null', 'fb', 'nofb'):
        d = os.path.join(HERE, f'tr_{case}_{label}' if case != 'nofb_uncoupled' else 'tr_nofb_uncoupled')
        f = os.path.join(d, 'dynamic.h5')
        if not os.path.exists(f):
            continue
        res = DynamicResults.from_hdf5(f)
        n, ns = res.mean_std('neutron_density')
        Fr, Fs = res.mean_std('fission_rate')
        if case == 'null':
            y = np.ones_like(n)
            sband = np.full_like(n, abs(eigen['k0'][1] / eigen['k0'][0]))
        elif case == 'fb':
            y = ref['n_avg']
            sband = 0.5 * (np.array(rep['pk']['band_hi']) - rep['pk']['band_lo'])
        else:
            y = np.array(rep['pk']['n_nofb'])
            nb = [pkr(r + dr, a, fb=False)['n_avg'] for dr in (-sr, sr)]
            sband = 0.5 * np.abs(nb[1] - nb[0])
        z = (n - y) / ns
        zt = (n - y) / np.hypot(ns, sband * (case != 'null'))
        log = json.load(open(os.path.join(d, 'coupling_log.json'))) \
            if os.path.exists(os.path.join(d, 'coupling_log.json')) else []
        adv = [e for e in log if 'step' in e]
        Tf = np.array([[e['Tf'] for e in adv if e['replica'] == k]
                       for k in range(res.n_replicas)]) if adv else None
        rep[case] = {'n_mc': n.tolist(), 'n_std': ns.tolist(), 'pk': y.tolist(),
                     'z': z.tolist(), 'rms_z': float(np.sqrt(np.mean(z**2))),
                     'rms_z_incl_pk_band': float(np.sqrt(np.mean(zt**2))),
                     'max_abs_z': float(np.max(np.abs(z))),
                     'F_over_F0': (Fr / eigen['F0_per_n']).tolist(),
                     'Tf_mean': Tf.mean(axis=0).tolist() if Tf is not None else None,
                     'Tf_std_replicas': Tf.std(axis=0, ddof=1).tolist() if Tf is not None else None,
                     'solver_wall_s_per_exchange': [float(np.median([e['solver_wall_s'] for e in adv])),
                                                    float(np.max([e['solver_wall_s'] for e in adv]))] if adv else None,
                     'roundtrip_s_median': float(np.median([e['roundtrip_s'] for e in adv])) if adv else None}
    # verification 4: feedback off == uncoupled, bitwise
    fa = os.path.join(HERE, f'tr_nofb_{label}', 'dynamic.h5')
    fu = os.path.join(HERE, 'tr_uncoupled', 'dynamic.h5')
    if os.path.exists(fa) and os.path.exists(fu):
        A = DynamicResults.from_hdf5(fa).data
        U = DynamicResults.from_hdf5(fu).data
        wc = DynamicResults.from_hdf5(fu).columns.index('wall_time')
        k = min(len(A), len(U))
        cols = DynamicResults.from_hdf5(fu).columns
        # the three track-length step integrals are OpenMP reductions whose
        # summation order is not fixed (IMPLEMENTATION_NOTES 3.2); all bank,
        # weight and population columns must be bitwise identical
        reduced = ('fission_rate', 'nu_fission_rate', 'neutron_density')
        exact = [j for j, c in enumerate(cols) if c not in reduced + ('wall_time',)]
        red = [cols.index(c) for c in reduced]
        rel = np.abs(A[:k][..., red] - U[:k][..., red]) / np.abs(U[:k][..., red])
        rep['nofb_vs_uncoupled'] = {
            'replicas_compared': int(k),
            'exact_columns_bitwise_equal': bool(np.array_equal(
                A[:k][..., exact], U[:k][..., exact])),
            'reduction_columns_max_rel_diff': float(rel.max())}
    json.dump(rep, open(os.path.join(HERE, f'results_D_{label}.json'), 'w'), indent=1)
    plot(rep, label)
    return rep


def plot(rep, label):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    tm = 0.5 * (TIMES[1:] + TIMES[:-1]) * 1e3
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
    pkd = rep['pk']
    ax[0].fill_between(tm, pkd['band_lo'], pkd['band_hi'], color='0.85',
                       label='PK+thermal, ±1σ(ρ, α_D)')
    ax[0].plot(tm, pkd['n_cont'], 'k-', label='PK + thermal (continuous)')
    ax[0].plot(tm, pkd['n_lagged'], 'k:', label='PK + thermal (lagged, MC grid)')
    ax[0].plot(tm, pkd['n_nofb'], 'C3--', label='PK, no feedback')
    for case, mk in (('fb', 'o'), ('nofb', 's'), ('null', '^')):
        if case in rep:
            ax[0].errorbar(tm, rep[case]['n_mc'], yerr=2 * np.array(rep[case]['n_std']),
                           fmt=mk, ms=3, label=f'MC {case} ±2σ')
    ax[0].set_xlabel('time [ms]')
    ax[0].set_ylabel('n(t)/n(0)')
    ax[0].legend(fontsize=7)
    ax[0].set_title(f'coupled to {label}: ρ_ext = {rep["eigen"]["rho_ext"]/rep["eigen"]["beta_eff"]:.2f} β')
    if 'fb' in rep:
        ax[1].plot(tm, rep['fb']['z'], 'o-', ms=3, label='feedback')
    if 'nofb' in rep:
        ax[1].plot(tm, rep['nofb']['z'], 's-', ms=3, label='no feedback')
    if 'null' in rep:
        ax[1].plot(tm, rep['null']['z'], '^-', ms=3, label='null')
    ax[1].axhline(2, color='0.6', lw=0.5)
    ax[1].axhline(-2, color='0.6', lw=0.5)
    ax[1].set_ylabel('z = (MC - PK)/σ_MC')
    ax[1].set_xlabel('time [ms]')
    ax[1].legend(fontsize=7)
    if 'fb' in rep and rep['fb']['Tf_mean'] is not None:
        ax[2].plot(TIMES[1:] * 1e3, rep['fb']['Tf_mean'], 'o', ms=3, label='MC-coupled (mean of replicas)')
    ax[2].plot(TIMES[1:] * 1e3, pkd['T_cont'], 'k-', label='PK + thermal')
    ax[2].set_xlabel('time [ms]')
    ax[2].set_ylabel('volume-averaged fuel T [K]')
    ax[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, f'D_feedback_{label}.png'), dpi=130)


if __name__ == '__main__' and len(sys.argv) > 1 and 'ipykernel' not in sys.modules:
    if sys.argv[1] == 'child':
        case, xdir, ppm1, F0, fb, cp = sys.argv[2:8]
        coupled_child(case, None if xdir == '-' else xdir, float(ppm1),
                      float(F0), bool(int(fb)), bool(int(cp)))
        sys.exit(0)
    os.chdir(HERE)
    try:
        if sys.argv[1] == 'eigen':
            stage_eigen()
        elif sys.argv[1] == 'verify_thermal':      # <xdir> <label>
            stage_verify_thermal(sys.argv[2], sys.argv[3])
        elif sys.argv[1] == 'transients':          # <xdir> <label>
            eg = json.load(open(os.path.join(HERE, 'eigen.json')))
            xd, lab = sys.argv[2], sys.argv[3]
            stage_transient(f'null_{lab}', eg, xd, feedback=True)
            stage_transient(f'fb_{lab}', eg, xd, feedback=True)
            stage_transient(f'nofb_{lab}', eg, xd, feedback=False)
            stage_transient('uncoupled', eg, None, feedback=False,
                            couple=False, batches=2)
        elif sys.argv[1] == 'analyze':             # <label>
            stage_analyze(json.load(open(os.path.join(HERE, 'eigen.json'))),
                          sys.argv[2])
    except Exception as e:
        stamp(sys.argv[1], 'FAILED', error=repr(e))
        raise
