"""Step 3: prompt-neutron decay constant (Rossi-alpha) of fast critical
assemblies from (a) IFP kinetics parameters and (b) dynamic-mode pulse
transients, compared with measured Rossi-alpha at delayed critical.

For each ICSBEP model (mit-crpg/benchmarks):
  eigen/   eigenvalue run, IFP (10 generations) -> k0, beta_eff, l = k0*Lambda,
           fission source bank (source.<B>.h5)
  pulse_dc/   dynamic mode, nu divided by k0 (system made exactly delayed
           critical, as in the experiments)  -> alpha_dyn,dc
  pulse_asis/ dynamic mode, nu not scaled (keff=1.0 in <dynamic>), i.e. the
           model as specified with its k0 != 1 -> alpha_dyn,asis
Pulse: N neutrons sampled from the eigenvalue fission source at t=0, no
precursors; census every dt = 0.1*tau (tau = l/beta_eff) up to 12*tau.
alpha_dyn = slope of ln n(t) fitted per replica on [T_A*tau, T_B*tau]
(higher modes gone, delayed background < 1 %); mean +- std/sqrt(R).

IFP predictions (one-group, prompt):
  alpha_IFP,dc   = -beta_eff / l                    (l = k0 Lambda_IFP)
  alpha_IFP,asis = (k0 (1 - beta_eff) - 1) / l = (rho - beta_eff)/Lambda_IFP

Usage: python rossi_alpha.py CASE [CASE ...]   (or 'all')
"""
import json
import os
import subprocess
import sys
import time

import numpy as np
import openmc
import openmc.lib

BENCH = os.path.expandvars('$OPENMC_TD_ROOT/benchmarks_validation/benchmarks/icsbep')
WORK = os.environ.get('WORK_DIR', os.path.expandvars('$OPENMC_TD_ROOT/benchmarks_validation/rossi'))
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))
EIG = dict(particles=int(os.environ.get('EIG_P', '50000')), inactive=50, batches=250)
N_PULSE = int(os.environ.get('N_PULSE', '30000'))
REPLICAS = int(os.environ.get('REPLICAS', '8'))
T_A, T_B, T_END, DT = 2.0, 8.0, 12.0, 0.1   # in units of tau
# second pass with more replicas: SUFFIX='_r24' REPLICAS=24 ONLY_DC=1
SUFFIX = os.environ.get('SUFFIX', '')
ONLY_DC = os.environ.get('ONLY_DC', '') == '1'

# measured alpha at delayed critical [1/s], as tabulated in
# arXiv:2606.00907 Table 4 (ICSBEP handbook / CSEWG BNL-19302 values)
CASES = {
    'godiva':     ('heu-met-fast-001/openmc/case-1', -1.110e6, 0.020e6),
    'jezebel':    ('pu-met-fast-001/openmc',         -0.640e6, 0.010e6),
    'flattop25':  ('heu-met-fast-028/openmc',        -0.382e6, 0.002e6),
    'flattoppu':  ('pu-met-fast-006/openmc',         -0.214e6, 0.005e6),
    'flattop23':  ('u233-met-fast-006/openmc',       -0.267e6, 0.005e6),
}


def load(case):
    d = os.path.join(BENCH, CASES[case][0])
    openmc.reset_auto_ids()
    return openmc.Model.from_xml(os.path.join(d, 'geometry.xml'),
                                 os.path.join(d, 'materials.xml'),
                                 os.path.join(d, 'settings.xml'))


def run(d):
    t = time.time()
    with open(os.path.join(d, 'out.txt'), 'w') as fh:
        subprocess.run(['openmc', '-s', str(THREADS)], cwd=d, check=True,
                       stdout=fh, stderr=subprocess.STDOUT)
    return time.time() - t


def eigen(case, root):
    d = os.path.join(root, 'eigen')
    sp = os.path.join(d, f"statepoint.{EIG['batches']}.h5")
    wall = None
    if not os.path.exists(sp):
        os.makedirs(d, exist_ok=True)
        m = load(case)
        s = m.settings
        s.run_mode = 'eigenvalue'
        s.particles, s.inactive, s.batches = (EIG['particles'], EIG['inactive'],
                                              EIG['batches'])
        s.ifp_n_generation = 10
        s.sourcepoint = {'batches': [EIG['batches']], 'separate': True,
                         'write': True}
        s.output = {'tallies': False}
        t = openmc.Tally(name='ifp')
        t.scores = ['ifp-time-numerator', 'ifp-beta-numerator',
                    'ifp-denominator']
        m.tallies = openmc.Tallies([t])
        m.export_to_model_xml(os.path.join(d, 'model.xml'))
        wall = run(d)
    with openmc.StatePoint(sp) as s:
        k0 = s.keff
        t = s.get_tally(name='ifp')
        def v(sc):
            return (t.get_values(scores=[sc]).ravel()[0],
                    t.get_values(scores=[sc], value='std_dev').ravel()[0])
        nt, snt = v('ifp-time-numerator')
        nb, snb = v('ifp-beta-numerator')
        de, sde = v('ifp-denominator')
    # ratio uncertainties (numerator/denominator treated as independent:
    # conservative, they are positively correlated)
    beta = nb / de
    sbeta = beta * np.hypot(snb / nb, sde / de)
    ell = nt / de                       # = k0 * Lambda_IFP  [s]
    sell = ell * np.hypot(snt / nt, sde / de)
    Lam = ell / k0.n
    a_dc = -beta / ell
    sa_dc = abs(a_dc) * np.hypot(sbeta / beta, sell / ell)
    a_as = (k0.n * (1 - beta) - 1) / ell
    sa_as = np.hypot(np.hypot(k0.s * (1 - beta), k0.n * sbeta) / ell,
                     abs(a_as) * sell / ell)
    return dict(k0=[k0.n, k0.s], beta_eff=[beta, sbeta], ell=[ell, sell],
                Lambda_IFP=[Lam, sell / k0.n], alpha_ifp_dc=[a_dc, sa_dc],
                alpha_ifp_asis=[a_as, sa_as], eigen_wall_s=wall)


def pulse(case, root, label, keff, tau):
    d = os.path.join(root, f'pulse_{label}{SUFFIX}')
    times = np.arange(0.0, T_END + 1e-9, DT) * tau
    h5 = os.path.join(d, 'dynamic.h5')
    wall = None
    if not os.path.exists(h5):
        os.makedirs(d, exist_ok=True)
        m = load(case)
        s = m.settings
        s.run_mode = 'fixed source'
        s.particles = N_PULSE
        s.batches = REPLICAS
        s.inactive = 0
        s.source = openmc.FileSource(os.path.join(
            root, 'eigen', f"source.{EIG['batches']}.h5"))
        s.output = {'tallies': False}
        s.dynamic = {'times': times.tolist(), 'particles': N_PULSE,
                     'precursors': N_PULSE, 'keff': keff}
        m.tallies = openmc.Tallies()
        m.export_to_model_xml(os.path.join(d, 'model.xml'))
        wall = run(d)
    res = openmc.lib.DynamicResults.from_hdf5(h5)
    nw = np.asarray(res['neutron_weight'])          # (replicas, steps)
    t_end = np.asarray(res.times)          # step ends t_1..t_N
    sel = (t_end >= T_A * tau) & (t_end <= T_B * tau)
    alphas = []
    for r in range(nw.shape[0]):
        y = np.log(nw[r, sel])
        alphas.append(np.polyfit(t_end[sel], y, 1)[0])
    alphas = np.array(alphas)
    # fit-window sensitivity (windows in units of tau)
    win = {}
    for a_, b_ in ((1.0, 6.0), (2.0, 8.0), (3.0, 10.0), (4.0, 12.0)):
        m_ = (t_end >= a_ * tau) & (t_end <= b_ * tau + 1e-15)
        aw = np.array([np.polyfit(t_end[m_], np.log(nw[r, m_]), 1)[0]
                       for r in range(nw.shape[0])])
        win[f'{a_:g}-{b_:g}tau'] = [aw.mean(), aw.std(ddof=1) / np.sqrt(len(aw))]
    # local slope of the replica-averaged population (plateau check)
    nm = nw.mean(axis=0)
    local = np.diff(np.log(np.concatenate([[1.0], nm]))) / np.diff(
        np.concatenate([[0.0], t_end]))
    return dict(alpha_dyn=[alphas.mean(), alphas.std(ddof=1) / np.sqrt(len(alphas))],
                alpha_replicas=alphas.tolist(), keff_scaling=keff,
                alpha_fit_windows=win,
                t_end=t_end.tolist(), n_mean=nm.tolist(),
                n_std=(nw.std(axis=0, ddof=1) / np.sqrt(nw.shape[0])).tolist(),
                local_alpha=local.tolist(), fit_window_s=[T_A * tau, T_B * tau],
                dt_s=DT * tau, n_steps=len(times) - 1, wall_s=wall,
                N=N_PULSE, replicas=int(nw.shape[0]))


def main(cases):
    for case in cases:
        root = os.path.join(WORK, case)
        os.makedirs(root, exist_ok=True)
        print('==', case, flush=True)
        s = eigen(case, root)
        tau = s['ell'][0] / s['beta_eff'][0]
        s.update(case=case, model=CASES[case][0],
                 alpha_measured=[CASES[case][1], CASES[case][2]], tau_s=tau)
        print(json.dumps({k: s[k] for k in ('k0', 'beta_eff', 'ell',
                          'alpha_ifp_dc', 'alpha_ifp_asis')}), flush=True)
        s['pulse_dc'] = pulse(case, root, 'dc', s['k0'][0], tau)
        labs = ('dc',)
        if not ONLY_DC:
            s['pulse_asis'] = pulse(case, root, 'asis', 1.0, tau)
            labs = ('dc', 'asis')
        for lab in labs:
            a, sa = s[f'pulse_{lab}']['alpha_dyn']
            b, sb = s[f'alpha_ifp_{lab}']
            s[f'z_dyn_vs_ifp_{lab}'] = (a - b) / np.hypot(sa, sb)
            print(lab, 'alpha_dyn', a, '+-', sa, 'alpha_ifp', b, '+-', sb,
                  'z', s[f'z_dyn_vs_ifp_{lab}'], flush=True)
        am, sam = s['alpha_measured']
        a, sa = s['pulse_dc']['alpha_dyn']
        s['C_over_E_dyn_dc'] = [a / am, abs(a / am) * np.hypot(sa / a, sam / am)]
        s['C_over_E_ifp_dc'] = [s['alpha_ifp_dc'][0] / am,
                                abs(s['alpha_ifp_dc'][0] / am) * np.hypot(
                                    s['alpha_ifp_dc'][1] / s['alpha_ifp_dc'][0], sam / am)]
        with open(os.path.join(root, f'summary{SUFFIX}.json'), 'w') as fh:
            json.dump(s, fh, indent=1)


if __name__ == '__main__':
    args = sys.argv[1:] or ['all']
    main(list(CASES) if args == ['all'] else args)
