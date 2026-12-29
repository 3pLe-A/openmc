"""Full-core pilot: steady temperature field by iteration, then a short coupled
transient (finite-volume thermal model) for cost, noise and the region-sum test."""
import json, os, subprocess, sys, time
import numpy as np, openmc, core, eig, channels_fd as cf
H = eig.H; NZ = 8; QTOT = 3411e6
def lin(P, npins):          # W/m per pin of each region from relative region powers
    return P / P.sum() * QTOT / (npins * (core.Z1 - core.Z0) / NZ * 1e-2)
def steady(tips, tag, final):
    """alternate eigenvalue runs and analytic pin temperatures"""
    T = None; src = None
    for i in range(3):
        r = eig.run(f'{tag}_it{i}', T, tips, particles=100000, batches=130 if i == 0 else 100, inactive=80 if i == 0 else 40, src=src)
        src = f'{H}/eig/{tag}_it{i}/statepoint.{130 if i == 0 else 100}.h5'
        q = lin(r['P'], r['npins']); Tn = cf.analytic_fuel_avg(q)
        print(tag, i, 'k', r['k'], 'q max/mean', q.max() / q.mean(), 'dT rms', np.std(Tn - (T if T is not None else core.T0)), flush=True)
        T = Tn if T is None else .5 * (T + Tn)
    r = eig.run(f'{tag}_final', T, tips, src=src, **final); q = lin(r['P'], r['npins'])
    print(tag, 'final k', r['k'], 'consistency dT rms', np.std(cf.analytic_fuel_avg(q) - T), {k: r[k] for k in ('F0', 'beta', 'Lambda') if k in r}, flush=True)
    return T, r, q
def transient(name, T, r, tips_step, times, N, M, reps, mode, thermal='fd', xch='', keff=None, ranks=1, threads=24, seed=1, ic=None, tips0=None):
    d = f'{H}/tr/{name}'; os.makedirs(d, exist_ok=True); m, _ = core.beavrs(NZ, tip_bank=tips0[0], tip_eject=tips0[1]); s = m.settings
    s.run_mode = 'fixed source'; s.particles, s.batches, s.seed = N, reps, seed
    s.dynamic = {'times': list(map(float, times)), 'particles': N, 'precursors': M, 'keff': float(keff or r['k'][0]), 'initial_condition': ic}
    t = openmc.Tally(tally_id=1, name='P'); t.filters = eig.region_filters(m); t.scores = ['fission']; m.tallies = openmc.Tallies([t])
    m.export_to_model_xml(d + '/model.xml'); P = r['P']; q0 = lin(P, r['npins'])
    json.dump(dict(nz=NZ, times=list(map(float, times)), tip_step=list(map(float, tips_step)), T0=np.asarray(T).tolist(), q0=q0.tolist(), F0=float(r['F0']), qtot=QTOT, frac_norm=1.0, mode=mode, thermal=thermal, xch=xch, particles=N), open(d + '/cfg.json', 'w'))
    cmd = (['mpirun', '-n', str(ranks), '--bind-to', 'none'] if ranks > 1 else []) + [sys.executable, '-W', 'ignore', H + '/coupled.py', 'child']
    t = time.time(); rc = subprocess.run(cmd, cwd=d, env=dict(os.environ, OMP_NUM_THREADS=str(threads), PYTHONPATH=H), stdout=open(d + '/out.txt', 'w'), stderr=subprocess.STDOUT).returncode
    print(name, 'rc', rc, 'wall', round(time.time() - t, 1), [l.strip() for l in open(d + '/out.txt') if l.startswith(('regions', 'region sum'))], flush=True); return rc
if __name__ == '__main__':
    tb, te = float(sys.argv[1]), float(sys.argv[2])
    T, r, q = steady((tb, tb), 'pilot', dict(particles=100000, batches=80, inactive=30, ic=100000))
    np.savez(H + '/pilot_state.npz', T=T, **r); ic = H + '/eig/pilot_final/initial_condition.h5'
    times = np.array([0, 5, 10, 20, 30, 40, 50]) * 1e-3
    kw = dict(tips_step=[te] * 6, times=times, ic=ic, tips0=(tb, tb))
    transient('mpi1', T, r, N=500, M=1000, reps=1, mode='space', ranks=1, threads=24, **dict(kw, times=times[:4], tips_step=[te] * 3))
    transient('mpi3', T, r, N=500, M=1000, reps=1, mode='space', ranks=3, threads=8, **dict(kw, times=times[:4], tips_step=[te] * 3))
    transient('cost', T, r, N=2000, M=6000, reps=4, mode='space', **kw)
