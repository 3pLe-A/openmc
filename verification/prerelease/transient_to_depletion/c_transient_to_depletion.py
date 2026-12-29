# %% [markdown]
# # Pre-release test C: transient -> depletion
#
# **The ~1 s transient here is a hand-over test only.** With 2 replicas
# of 300 particles it cannot verify kinetics; it provides a power history
# and an end state to exercise the transient -> depletion hand-over.
#
# Entry point: the burned pin cell of test B (35 MWd/kgHM, ENDF/B-VIII.0,
# full ENDF/B-VIII.0 chain). A ~1 s dynamic MC transient (boron dilution,
# rho_dyn ~ +0.3 beta_eff of the burned fuel) is run in a cheap
# configuration; its end state and its power history are then handed to the
# depletion module:
#
# 1. **state hand-over** - the post-transient model (diluted boron)
#    continues in `CoupledOperator` from the depletion `Results` of test B
#    (`prev_results`);
# 2. **history hand-over** - the relative power F(t)/F(0) of the transient,
#    scaled by the known initial power P0, is integrated per time bin and
#    used as depletion intervals (`power=[...]` per bin).
#
# Checks: energy release / burnup increment of the depletion results vs an
# independent integral of the MC power curve and vs fission rates x Q;
# continuity of time, burnup and inventory across the hand-over; inventory
# difference vs a reference that ignores the transient - long-lived
# nuclides, I-135/Xe-135 and short-lived fission products (delayed-neutron
# precursor-type: Br-87, I-137, Br-88, Rb-94, Kr-90 ...).
#
# The noise-free inventory comparison uses `IndependentOperator` with one
# fixed set of one-group cross sections and flux (from one transport
# solution of the burned state) for both the history and the reference
# run; a coupled run would bury a 1e-5 effect under transport noise.
#
# **User steps:** run test B first (`b_depl_transient.py`), then this
# script: `python c_transient_to_depletion.py all`.
#
# **Expected:** the 1 s transient releases ~1.4 P0*s; the burnup increment
# is ~1.4e-8 of the total burnup - invisible in long-lived inventories
# (relative differences ~1e-8...1e-6), while nuclides with half-lives
# shorter than ~1 min carry the transient (relative differences of tens of
# percent at t = 1 s, decaying within minutes). I-135/Xe-135 change by
# ~1e-5 relative.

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
B = os.path.join(os.path.dirname(HERE), 'depletion_to_transient')
sys.path.insert(0, B)
import b_depl_transient as b  # model, materials, constants of test B

XS, CHAIN = b.XS, b.CHAIN
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))
TL = os.path.join(HERE, 'timeline.json')
# cheap transient configuration (cost ~ N * T / Lambda per replica)
N = int(os.environ.get('C_N', '1000'))
REPLICAS = int(os.environ.get('C_REPLICAS', '4'))
T_END = 1.0
TIMES = np.unique(np.concatenate([np.linspace(0, 0.01, 6),
                                  [0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5,
                                   0.6, 0.7, 0.8, 0.9, 1.0]]))
# depletion bins for the coupled history hand-over (energy preserving)
COUPLED_BINS = [0.0, 0.01, 0.1, 0.5, 1.0]
# after the transient: decay/depletion at P0
POST = [10.0, 50.0, 240.0, 3300.0, 3 * 3600.0, 20 * 3600.0]   # seconds
WATCH = ['U235', 'U238', 'Pu239', 'Pu241', 'Cs137', 'Nd148', 'I135',
         'Xe135', 'Sm149', 'I131', 'Br87', 'Br88', 'I137', 'I138', 'Rb94',
         'Kr90', 'Kr91', 'Xe140', 'Cs141', 'Y98', 'Sr98', 'Nb100']


def stamp(stage, event, **kw):
    tl = json.load(open(TL)) if os.path.exists(TL) else []
    tl.append(dict(stage=stage, event=event, utc=datetime.now(
        timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), **kw))
    json.dump(tl, open(TL, 'w'), indent=1)


def b_results():
    return openmc.deplete.Results(os.path.join(B, 'deplete',
                                               'depletion_results.h5'))


def p0_watts():
    info = json.load(open(os.path.join(B, 'export.json')))
    return b.POWER_DENSITY * info['hm_mass_g'], info['hm_mass_g']


# %% [markdown]
# ## 1. The ~1 s transient (burned initial condition of test B)
# F(0) is the steady fission rate per unit neutron population, taken from
# the mean fission rate of test B's null transient (10 replicas x 21
# steps), so F(t)/F(0) = 1 for an unperturbed transient.

# %%
def stage_transient():
    d = os.path.join(HERE, 'transient_1s')
    if os.path.exists(os.path.join(d, 'dynamic.h5')):
        return
    os.makedirs(d, exist_ok=True)
    boron = json.load(open(os.path.join(B, 'boron.json')))
    ppm = boron['cases']['plus']['ppm']
    m = b.build_model(b.burned_fuel())
    s = m.settings
    s.run_mode = 'fixed source'
    s.particles = N
    s.batches = REPLICAS
    s.dynamic = {'times': TIMES, 'particles': N, 'precursors': N,
                 'initial_condition': os.path.join(B, 'kin_burned',
                                                   'initial_condition.h5')}
    m.export_to_model_xml(os.path.join(d, 'model.xml'))
    stamp('transient_1s', 'start', N=N, replicas=REPLICAS, ppm=ppm)
    t = time.time()
    r = subprocess.run([sys.executable, os.path.join(B, 'b_depl_transient.py'),
                        'child', str(ppm)], cwd=d,
                       stdout=open(os.path.join(d, 'out.txt'), 'w'),
                       stderr=subprocess.STDOUT)
    stamp('transient_1s', 'end', wall_s=time.time() - t, returncode=r.returncode)


def stage_f0():
    """Steady fission rate per unit neutron population of the burned state
    (fission / inverse-velocity, eigenvalue run, same k-normalization
    independent ratio). Much more precise than the null-transient mean."""
    d = os.path.join(HERE, 'f0_eigen')
    sp = os.path.join(d, 'statepoint.100.h5')
    if not os.path.exists(sp):
        os.makedirs(d, exist_ok=True)
        m = b.build_model(b.burned_fuel())
        m.settings.particles, m.settings.batches, m.settings.inactive = 40000, 100, 20
        t = openmc.Tally(name='F0')
        t.scores = ['fission', 'inverse-velocity']
        m.tallies = openmc.Tallies([t])
        m.export_to_model_xml(os.path.join(d, 'model.xml'))
        stamp('f0_eigen', 'start')
        tt = time.time()
        subprocess.run(['openmc', '-s', str(THREADS)], cwd=d,
                       stdout=open(os.path.join(d, 'out.txt'), 'w'))
        stamp('f0_eigen', 'end', wall_s=time.time() - tt)
    t = openmc.StatePoint(sp).get_tally(name='F0')
    f, iv = (t.get_values(scores=[x]).ravel()[0] for x in ('fission', 'inverse-velocity'))
    sf, siv = (t.get_values(scores=[x], value='std_dev').ravel()[0]
               for x in ('fission', 'inverse-velocity'))
    return f / iv, float(np.hypot(sf / f, siv / iv))


def power_history():
    from openmc.lib.dynamic import DynamicResults
    null = DynamicResults.from_hdf5(os.path.join(B, 'transient_null', 'dynamic.h5'))
    F0_null = null['fission_rate'].mean()
    sF0_null = null['fission_rate'].mean(axis=1).std(ddof=1) / np.sqrt(null.n_replicas)
    F0, rel_sF0 = stage_f0()
    sF0 = rel_sF0 * F0
    power_history.check = {'F0_eigen': F0, 'F0_eigen_rel_std': rel_sF0,
                           'F0_null_transient': float(F0_null),
                           'F0_null_rel_std': float(sF0_null / F0_null)}
    res = DynamicResults.from_hdf5(os.path.join(HERE, 'transient_1s', 'dynamic.h5'))
    f, fs = res.mean_std('fission_rate')
    # census times t_0..t_N from the step bounds of the first replica
    t = np.concatenate([[res['t_start'][0, 0]], res['t_end'][0]])
    return t, f / F0, fs / F0, F0, sF0


# %% [markdown]
# ## 2. Energy of the transient: independent hand calculation
# E = P0 * sum_k (F_k/F0) * dt_k  (step averages are exact integrals of the
# MC estimate over each step). Burnup increment = E / m_HM.

# %%
def hand_energy():
    t, rel, srel, F0, sF0 = power_history()
    P0, hm = p0_watts()
    dt = np.diff(t)
    E = P0 * np.sum(rel * dt)
    sE = P0 * np.sqrt(np.sum((srel * dt)**2))
    return {'P0_W': P0, 'hm_g': hm, 'E_J': E, 'E_std_J': sE,
            'E_over_P0s': E / P0, 'dBU_MWd_kg': mwd_per_kg(E, hm),
            'F0': F0, 'F0_rel_std': sF0 / F0, 'F0_check': power_history.check,
            'times': t.tolist(), 'rel_power': rel.tolist(),
            'rel_power_std': srel.tolist()}


# %% [markdown]
# ## 3. Coupled hand-over (state and history)
# Both continue `CoupledOperator` from test B's Results. History: four
# bins of the transient with their bin-averaged power, then 1 h at P0.
# State: the diluted-boron model, 1 s at P0 then 1 h at P0 (the power of
# the transient itself is not represented - that is what (2) adds).
# Transport per step: 10k x 60 (cheap; these runs show the mechanics and
# the bookkeeping; the inventory comparison is in section 4).

# %%
def coupled(name, ppm, steps, powers):
    d = os.path.join(HERE, name)
    out = os.path.join(d, 'depletion_results.h5')
    if os.path.exists(out):
        return out
    os.makedirs(d, exist_ok=True)
    cwd = os.getcwd()
    os.chdir(d)
    model = b.build_model(b.fresh_fuel(), ppm)   # fuel replaced by prev_results
    model.settings.particles = 10000
    model.settings.batches = 60
    model.settings.inactive = 15
    op = openmc.deplete.CoupledOperator(
        model, chain_file=CHAIN, prev_results=b_results(),
        reaction_rate_mode='flux',
        reaction_rate_opts={
            'energies': openmc.mgxs.GROUP_STRUCTURES['SHEM-361'],
            'reactions': ['fission', '(n,gamma)'],
            'nuclides': b.DIRECT_NUCLIDES})
    stamp(name, 'start', steps=steps, powers=powers)
    t = time.time()
    openmc.deplete.PredictorIntegrator(op, steps, power=powers).integrate()
    stamp(name, 'end', wall_s=time.time() - t)
    os.chdir(cwd)
    return out


def stage_coupled():
    he = hand_energy()
    P0 = he['P0_W']
    t = np.array(he['times'])
    rel = np.array(he['rel_power'])
    # energy-preserving rebinning of the MC power history
    pw = []
    for a, c in zip(COUPLED_BINS[:-1], COUPLED_BINS[1:]):
        m = (t[:-1] >= a - 1e-12) & (t[1:] <= c + 1e-12)
        pw.append(P0 * np.sum(rel[m] * np.diff(t)[m]) / (c - a))
    steps_h = list(np.diff(COUPLED_BINS)) + [3600.0]
    boron = json.load(open(os.path.join(B, 'boron.json')))
    ppm = boron['cases']['plus']['ppm']
    coupled('coupled_history', ppm, steps_h, pw + [P0])
    coupled('coupled_state', ppm, [1.0, 3600.0], [P0, P0])
    return pw


# %% [markdown]
# ## 4. Noise-free inventory comparison (IndependentOperator)
# One transport solution of the burned state gives one-group microscopic
# cross sections and the flux; both runs below use them unchanged.
# * history: the 17 MC time bins with their powers, then POST at P0;
# * reference: identical step grid, constant P0.

# %%
def stage_independent():
    d = os.path.join(HERE, 'independent')
    os.makedirs(d, exist_ok=True)
    cwd = os.getcwd()
    os.chdir(d)
    if not os.path.exists('micro.csv'):
        stamp('microxs', 'start')
        model = b.build_model(b.burned_fuel())
        model.settings.particles = 20000
        model.settings.batches = 120
        model.settings.inactive = 20
        fuel = [m for m in model.materials if m.id == 1][0]
        fluxes, micros = openmc.deplete.get_microxs_and_flux(
            model, [fuel], chain_file=CHAIN, reaction_rate_mode='flux',
            energies='SHEM-361')
        micros[0].to_csv('micro.csv')
        np.save('flux.npy', fluxes[0])
        stamp('microxs', 'end')
    he = hand_energy()
    P0 = he['P0_W']
    t = np.array(he['times'])
    rel = np.array(he['rel_power'])
    steps = list(np.diff(t)) + POST
    runs = {'history': list(P0 * rel) + [P0] * len(POST),
            'reference': [P0] * len(steps)}
    out = {}
    for name, powers in runs.items():
        f = f'{name}.h5'
        if not os.path.exists(f):
            mats = openmc.Materials.from_xml(os.path.join(B, 'burned_materials.xml'))
            fuel = [m for m in mats if m.id == 1][0]
            fuel.volume = b.V_FUEL
            fuel.depletable = True
            op = openmc.deplete.IndependentOperator(
                openmc.Materials([fuel]), [np.load('flux.npy')],
                [openmc.deplete.MicroXS.from_csv('micro.csv')], chain_file=CHAIN,
                normalization_mode='fission-q')
            stamp(f'independent_{name}', 'start')
            openmc.deplete.PredictorIntegrator(op, steps, power=powers).integrate(
                path=f)
            stamp(f'independent_{name}', 'end')
        out[name] = f
    os.chdir(cwd)
    return out


# %% [markdown]
# ## 5. Analysis

# %%
def mwd_per_kg(E_joule, hm_g):
    """Burnup increment [MWd/kgHM] of an energy release [J]."""
    return E_joule / (86400.0 * 1e6) / (hm_g / 1000.0)


def stage_analyze():
    he = hand_energy()
    P0, hm = he['P0_W'], he['hm_g']
    rep = {'hand': he, 'config': {'N': N, 'replicas': REPLICAS,
                                  'times': TIMES.tolist()}}
    # coupled history: energy in the first len(COUPLED_BINS)-1 new steps
    rb = b_results()
    nb = len(rb)
    for name in ('coupled_history', 'coupled_state'):
        res = openmc.deplete.Results(os.path.join(HERE, name,
                                                  'depletion_results.h5'))
        t = res.get_times('s')
        P = np.array([r.source_rate for r in res]).ravel()
        new = slice(nb - 1, None)
        tn = t[new]
        Pn = P[new]
        E_steps = Pn[:-1] * np.diff(tn)
        # continuity across the hand-over: B's last state == first state here
        cont = []
        for nuc in ('U235', 'Pu239', 'Xe135', 'Cs137'):
            x0 = rb.get_atoms('1', nuc)[1][-1]
            x1 = res.get_atoms('1', nuc)[1][nb - 1]
            cont.append([nuc, float(x0), float(x1), float(x1 / x0 - 1)])
        rep[name] = {'n_steps_prev': nb, 'n_steps_total': len(res),
                     't_prev_end_d': float(rb.get_times('d')[-1]),
                     't_new_start_d': float(t[nb - 1] / 86400),
                     'powers_W': Pn[:-1].tolist(), 'step_s': np.diff(tn).tolist(),
                     'E_steps_J': E_steps.tolist(),
                     'continuity': cont}
        if name == 'coupled_history':
            k = len(COUPLED_BINS) - 1
            rep[name]['E_transient_J'] = float(E_steps[:k].sum())
            rep[name]['E_transient_rel_to_hand'] = float(E_steps[:k].sum() / he['E_J'] - 1)
    # independent runs
    ind = {n: openmc.deplete.Results(os.path.join(HERE, 'independent', f'{n}.h5'))
           for n in ('history', 'reference')}
    t = ind['history'].get_times('s')
    k_end = len(TIMES) - 1        # index of t = 1 s
    comp = {}
    for nuc in WATCH:
        try:
            h = ind['history'].get_atoms('1', nuc)[1]
            r = ind['reference'].get_atoms('1', nuc)[1]
        except Exception:
            continue
        with np.errstate(divide='ignore', invalid='ignore'):
            rel = np.where(r > 0, h / r - 1, np.nan)
        comp[nuc] = {'rel_diff': rel.tolist()}
    E = {}
    for n, res in ind.items():
        P = np.array([r.source_rate for r in res]).ravel()
        tt = res.get_times('s')
        E[n] = {'E_first_1s_J': float(np.sum(P[:k_end] * np.diff(tt)[:k_end])),
                'E_total_J': float(np.sum(P[:-1] * np.diff(tt)))}
    rep['independent'] = {'t_s': t.tolist(), 'k_end_transient': k_end,
                          'energy': E, 'nuclides': comp}
    dE = E['history']['E_first_1s_J'] - E['reference']['E_first_1s_J']
    rep['independent']['excess_energy_J'] = dE
    rep['independent']['excess_energy_hand_J'] = he['E_J'] - P0 * 1.0
    rep['independent']['dBU_total_MWd_kg'] = mwd_per_kg(E['history']['E_total_J'], hm)
    json.dump(rep, open(os.path.join(HERE, 'results_C.json'), 'w'), indent=1)
    plot(rep)
    return rep


def plot(rep):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
    he = rep['hand']
    t = np.array(he['times'])
    tm = 0.5 * (t[1:] + t[:-1])
    ax[0].errorbar(tm, he['rel_power'], yerr=2 * np.array(he['rel_power_std']),
                   fmt='o-', ms=3)
    ax[0].set_xscale('log')
    ax[0].set_xlabel('time [s]')
    ax[0].set_ylabel('P(t)/P0 (step average, ±2σ)')
    ax[0].set_title(f"1 s transient (hand-over test only: 2 replicas × 300), "
                    f"E = {he['E_over_P0s']:.2f} ± {he['E_std_J'] / he['P0_W']:.2f} P0·s",
                    fontsize=9)
    ind = rep['independent']
    tt = np.array(ind['t_s'])
    for nuc, c in ind['nuclides'].items():
        y = np.abs(np.array(c['rel_diff']))
        if np.all(~np.isfinite(y[1:])) or np.nanmax(y[1:]) == 0:
            continue
        ax[1].loglog(tt[1:], y[1:], label=nuc)
    ax[1].axvline(1.0, color='k', lw=0.5)
    ax[1].set_xlabel('time after start of transient [s]')
    ax[1].set_ylabel('|N_history/N_reference - 1|')
    ax[1].legend(fontsize=6, ncol=3)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'C_transient_depletion.png'), dpi=130)


if __name__ == '__main__' and len(sys.argv) > 1 and 'ipykernel' not in sys.modules:
    os.chdir(HERE)
    what = sys.argv[1]
    try:
        if what in ('all', 'transient'):
            stage_transient()
        if what in ('all', 'coupled'):
            stage_coupled()
        if what in ('all', 'independent'):
            stage_independent()
        if what in ('all', 'analyze'):
            stage_analyze()
    except Exception as e:
        stamp(what, 'FAILED', error=repr(e))
        raise
