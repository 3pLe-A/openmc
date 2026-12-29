"""Full-core feedback production. stages: static | tr CASE THERMAL N M REPS SEED [XCH]"""
import json, os, sys, time
from datetime import datetime, timezone
import numpy as np, core, eig, channels_fd as cf
from pilot_fc import lin, transient
H = eig.H; TB, TE = core.Z0, core.Z1
TIMES = np.concatenate([np.arange(0, 20, 5), np.arange(20, 301, 10)]) * 1e-3      # 4 x 5 ms, 28 x 10 ms

def stamp(stage, event, **kw):
    f = H + '/timeline.json'; tl = json.load(open(f)) if os.path.exists(f) else []
    tl.append(dict(stage=stage, event=event, utc=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), **kw)); json.dump(tl, open(f, 'w'), indent=1)

def go(name, *a, **k):
    stamp(name, 'start'); r = eig.run(name, *a, **k); stamp(name, 'end', k=np.asarray(r['k']).tolist()); print(name, r['k'], flush=True); return r

def static():
    s = np.load(H + '/pilot_state.npz'); q = lin(s['P'], s['npins']); T = .5 * (s['T'] + cf.analytic_fuel_avg(q)); src = H + '/eig/pilot_final/statepoint.80.h5'
    for i in range(2):              # temperature field at full power, rods in
        r = go(f'T{i}', T, (TB, TB), particles=200000, batches=40 + 100 * (i + 1), inactive=40, src=src, seed=11 + i)
        src = f'{H}/eig/T{i}/statepoint.{40 + 100 * (i + 1)}.h5'; T = cf.analytic_fuel_avg(lin(r['P'], r['npins']))
    np.save(H + '/T0.npy', T)
    a = dict(particles=200000, inactive=40)
    r0 = go('k0', T, (TB, TB), batches=1240, src=src, seed=21, ifp=True, **a)
    go('ic', T, (TB, TB), particles=500000, batches=50, inactive=30, src=src, seed=22, ic=500000)
    r1 = go('k1', T, (TB, TE), batches=1240, src=src, seed=23, ifp=True, **a)
    go('k1_p100', T + 100., (TB, TE), batches=440, src=src, seed=24, **a)
    np.savez(H + '/state.npz', T=T, **r0)

CASES = {'null': (TB, 'space'), 'space': (TE, 'space'), 'mean': (TE, 'mean'), 'off': (TE, 'off')}
def tr(case, thermal, N, M, reps, seed, xch=''):
    s = np.load(H + '/state.npz'); tip, mode = CASES[case]; name = f'{case}_{thermal}_s{seed}'
    stamp(name, 'start', N=N, M=M, reps=reps)
    rc = transient(name, s['T'], s, [tip] * (len(TIMES) - 1), TIMES, N, M, reps, mode, thermal=thermal, xch=xch, ic=H + '/eig/ic/initial_condition.h5', tips0=(TB, TB), seed=seed)
    stamp(name, 'end', rc=rc); return rc

if __name__ == '__main__':
    if sys.argv[1] == 'static': static()
    else: sys.exit(tr(sys.argv[2], sys.argv[3], *map(int, sys.argv[4:8]), *(sys.argv[8:])))
