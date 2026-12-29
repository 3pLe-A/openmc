"""C5G7-TD transients: queue of single-thread jobs (independent replicas).
usage: td2d.py run CASE N M REPS_PER_JOB JOBS | td2d.py child"""
import json, os, subprocess, sys, time
import numpy as np
import td_run as T, c5g7
H = T.HERE; DT = 0.025; NS = 120; TIMES = (np.arange(NS + 1) * DT).round(6).tolist()
MID = (np.arange(40) + .5) / 40          # ramp value at the step midpoints
HC = c5g7.HCORE

def case(name):
    """(build kwargs, material of each step, target cells)"""
    if name == 'null':  return dict(rod_levels=[0.0]), ['rod_0'] * NS, ['bank1']
    if name == 'TD0-1': return dict(rod_levels=[0.0, 0.05, 0.10]), ['rod_2'] * 40 + ['rod_1'] * 40 + ['rod_0'] * 40, ['bank1']
    if name in ('TD1-1', 'TD2-1'):
        fm = 0.01 if name == 'TD1-1' else 0.10
        lv = [f'rod_{i}' for i in range(40)]
        return dict(rod_levels=[0.0 + fm * x for x in MID] + [0.0]), lv + lv[::-1] + ['rod_40'] * 40, ['bank1']
    if name == 'TD3-4':
        lv = [f'mod_{i}' for i in range(40)]
        return dict(mod_levels=[1 - .2 * x for x in MID] + [1.0]), lv + lv[::-1] + ['mod_40'] * 40, 'modcore'
    if name == 'TD4-1':      # 3D, 0-5 s: bank 1 one third in at 2 s, out again at 4 s
        t = (np.arange(200) + .5) * DT; f = np.where(t < 2, t / 6, np.where(t < 4, (4 - t) / 6, 0.0))
        return dict(three_d=True), (HC * (1 - f)).tolist(), 'tip'
    raise KeyError(name)

def child():
    import openmc.lib
    c = json.load(open('case.json')); openmc.lib.init(['-s', '1'])
    M = {m.name: m for m in openmc.lib.materials.values()}
    cells = [x for x in openmc.lib.cells.values() if (x.name.startswith('modcore_') if c['targets'] == 'modcore' else x.name in c['targets'])]
    if c['targets'] == 'tip':
        cells = [x for x in openmc.lib.cells.values() if x.name == 'bank1']; assert len(cells) == 1
        def move(step, t0, t1): cells[0].translation = (0., 0., c['levels'][step])
        openmc.lib.run_dynamic(before_step=move); openmc.lib.finalize(); return
    assert len(cells) == (9 if c['targets'] == 'modcore' else 1), len(cells)
    def before(step, t0, t1):
        for x in cells: x.fill = M[c['levels'][step]]
    openmc.lib.run_dynamic(before_step=before); openmc.lib.finalize()

def run(name, N, M, R, J, workers=24, tag=''):
    kw, lev, tg = case(name); dim = '3d' if name.startswith('TD4') else '2d'; S = json.load(open(f'{H}/static_{dim}.json'))
    base = f'{H}/prod2d/{name}{tag}'; todo = list(range(J)); live = {}
    os.makedirs(base, exist_ok=True); T.stamp(name + tag, 'start', N=N, M=M, reps=R * J)
    env = dict(os.environ, OMP_NUM_THREADS='1'); bad = 0
    while todo or live:
        while todo and len(live) < workers:
            j = todo.pop(0); d = f'{base}/j{j:03d}'
            if os.path.exists(d + '/dynamic.h5'): continue
            m = c5g7.build(d, **kw); s = m.settings
            s.run_mode = 'fixed source'; s.particles, s.batches = N, R
            s.seed = 15485863 * (j + 1) + 2 * sum(map(ord, name + tag)) + 1
            s.dynamic = {'times': (np.arange(len(lev) + 1) * DT).round(6).tolist(), 'particles': N, 'precursors': M, 'keff': S['k0']['k'][0],
                         'initial_condition': f'{H}/static_{dim}_ic/initial_condition.h5'}
            m.export_to_model_xml(d + '/model.xml'); json.dump({'levels': lev, 'targets': tg}, open(d + '/case.json', 'w'))
            live[j] = subprocess.Popen([sys.executable, '-W', 'ignore', H + '/td2d.py', 'child'], cwd=d, env=env,
                                       stdout=open(d + '/out.txt', 'w'), stderr=subprocess.STDOUT)
        time.sleep(1)
        for j in [j for j, p in live.items() if p.poll() is not None]:
            rc = live.pop(j).returncode
            if rc: bad += 1; print(name, 'job', j, 'FAILED', rc, flush=True)
    T.stamp(name + tag, 'end', failed_jobs=bad); print(name, 'done, failed jobs:', bad, flush=True)

if __name__ == '__main__':
    child() if sys.argv[1] == 'child' else run(sys.argv[2], *map(int, sys.argv[3:7]))
