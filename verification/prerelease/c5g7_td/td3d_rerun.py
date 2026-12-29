"""Second run of the 3D null and TD4-1: pooled k0, settled initial state, new seeds. usage: td3d_rerun.py ic | null J | td4 J | child"""
import json, os, subprocess, sys, time, numpy as np
import td_run as T, c5g7, td2d
H = T.HERE; STEPS = 200; IC = f'{H}/static_3d_ic2'
def ic():
    q = T.summary(T.static('static_3d_ic2', particles=1000000, batches=340, inactive=300, ic=1000000, seed=7701, three_d=True))
    json.dump({k: np.asarray(v).tolist() for k, v in q.items() if k in ('k', 'F0_per_n')}, open(H + '/ic2.json', 'w'), indent=1)
def run(name, J, workers=24, N=2000, M=2000, R=2, out='rerun3d'):
    kw, lev, tg = td2d.case('TD4-1'); lev = [float(td2d.HC)] * STEPS if name == 'null' else lev
    k0 = json.load(open(H + '/k0_pooled.json'))['k0']; base = f'{H}/{out}/{name}'; os.makedirs(base, exist_ok=True)
    todo = list(range(J)); live = {}; bad = 0; env = dict(os.environ, OMP_NUM_THREADS='1'); T.stamp('rerun_' + name, 'start', N=N, M=M, reps=R * J)
    while todo or live:
        while todo and len(live) < workers:
            j = todo.pop(0); d = f'{base}/j{j:03d}'
            if os.path.exists(d + '/dynamic.h5'): continue
            m = c5g7.build(d, **kw); s = m.settings; s.run_mode = 'fixed source'; s.particles, s.batches = N, R
            s.seed = 32452843 * (j + 1) + {'null': 1000003, 'TD4-1': 11000027}[name]
            s.dynamic = {'times': (np.arange(len(lev) + 1) * td2d.DT).round(6).tolist(), 'particles': N, 'precursors': M, 'keff': k0, 'initial_condition': IC + '/initial_condition.h5'}
            m.export_to_model_xml(d + '/model.xml'); json.dump({'levels': lev, 'targets': tg}, open(d + '/case.json', 'w'))
            live[j] = subprocess.Popen([sys.executable, '-W', 'ignore', H + '/td2d.py', 'child'], cwd=d, env=env, stdout=open(d + '/out.txt', 'w'), stderr=subprocess.STDOUT)
        time.sleep(1)
        for j in [j for j, p in live.items() if p.poll() is not None]:
            rc = live.pop(j).returncode
            if rc: bad += 1; print(name, 'job', j, 'FAILED', rc, flush=True)
    T.stamp('rerun_' + name, 'end', failed_jobs=bad); print(name, 'done, failed jobs:', bad, flush=True)
if __name__ == '__main__':
    ic() if sys.argv[1] == 'ic' else run({'null': 'null', 'td4': 'TD4-1'}[sys.argv[1]], int(sys.argv[2]))
