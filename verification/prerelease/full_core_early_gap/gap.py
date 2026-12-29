"""Early-gap study, BEAVRS rod withdrawal, feedback off.
  gap.py fm STATE SEED ACTIVE [PARTICLES]    STATE = in | out: static run + fission matrix by region
  gap.py tr CASE N M REPS SEED [HALF]        CASE = unif | rod: 0-0.1 s, same starting state as test I
core.py, eig.py, coupled.py, pilot_fc.py, channels_fd.py are unchanged copies from ../full_core_feedback."""
import json, os, subprocess, sys
from datetime import datetime, timezone
import numpy as np, openmc, core, eig
from pilot_fc import transient
H = os.path.dirname(os.path.abspath(__file__)); OLD = os.path.expandvars('$OPENMC_TD_ROOT/prerelease/full_core_feedback')
TB, TE = core.Z0, core.Z1; NC = 1800; RHO = 590e-5; INACT = 40
assert eig.H == H
def stamp(stage, event, **kw):
    with open(H + '/timeline.jsonl', 'a') as f: f.write(json.dumps(dict(stage=stage, event=event, utc=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), **kw)) + '\n')
def fm(state, seed, active, particles=200000):
    name = f'fm_{state}_s{seed}'; d = f'{H}/eig/{name}'; os.makedirs(d)
    m, _ = core.beavrs(8, tip_bank=TB, tip_eject=TB if state == 'in' else TE); s = m.settings
    s.particles, s.batches, s.inactive, s.seed = particles, INACT + active, INACT, seed; s.sourcepoint = {'write': False}
    s.source = openmc.FileSource(f'{OLD}/eig/{"k0" if state == "in" else "k1"}/statepoint.1240.h5')
    me = core.region_mesh(8); born = openmc.MeshBornFilter(me)
    a = openmc.Tally(tally_id=1, name='P'); a.filters = eig.region_filters(m); a.scores = ['fission']
    b = openmc.Tally(name='F'); b.filters = [born, openmc.MeshFilter(me)]; b.scores = ['nu-fission', 'delayed-nu-fission', 'fission']; b.estimator = 'collision'
    c = openmc.Tally(name='life'); c.filters = [born]; c.scores = ['inverse-velocity']
    m.tallies = openmc.Tallies([a, b, c]); m.export_to_model_xml(d + '/model.xml')
    json.dump({'T': np.load(OLD + '/T0.npy').tolist()}, open(d + '/cfg.json', 'w')); stamp(name, 'start', particles=particles, active=active)
    subprocess.run([sys.executable, '-W', 'ignore', H + '/eig.py', 'child'], cwd=d, stdout=open(d + '/out.txt', 'w'), stderr=subprocess.STDOUT, check=True)
    sp = openmc.StatePoint(f'{d}/statepoint.{INACT + active}.h5'); mp = np.load(d + '/map.npz')
    x = sp.get_tally(name='F').mean.reshape(NC, NC, 3)          # [born j, fission i, score]
    np.savez_compressed(d + '/fm.npz', nu=x[..., 0], nud=x[..., 1], fis=x[..., 2], life=sp.get_tally(name='life').mean.ravel(), k=[sp.keff.n, sp.keff.s], kgen=sp.k_generation, fuelled=mp['fuelled'], npins=mp['npins'], P=sp.get_tally(name='P').mean.reshape(-1, NC).sum(0))
    stamp(name, 'end', k=[sp.keff.n, sp.keff.s]); print(name, sp.keff, flush=True)
def tr(case, N, M, reps, seed, half=0):
    s = dict(np.load(OLD + '/state.npz')); T = s.pop('T'); k0 = float(s['k'][0])
    t = np.concatenate([np.arange(0, 20, 5), np.arange(20, 101, 10)]) * 1e-3
    if half: t = np.sort(np.concatenate([t, .5 * (t[1:] + t[:-1])]))
    tip, keff = (TB, k0 * (1 - RHO)) if case == 'unif' else (TE, k0); name = f'{case}_N{N}_h{half}_s{seed}'; assert not os.path.exists(f'{H}/tr/{name}')
    stamp(name, 'start', N=N, M=M, reps=reps, keff=keff)
    rc = transient(name, T, s, [tip] * (len(t) - 1), t, N, M, reps, 'off', keff=keff, ic=OLD + '/eig/ic/initial_condition.h5', tips0=(TB, TB), seed=seed, threads=int(os.environ.get("OMP_NUM_THREADS", 24)))
    stamp(name, 'end', rc=rc); return rc
if __name__ == '__main__':
    a = sys.argv[2:]
    if sys.argv[1] == 'fm': fm(a[0], *map(int, a[1:]))
    else: sys.exit(tr(a[0], *map(int, a[1:])))
