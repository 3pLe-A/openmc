"""C5G7-TD static + transient stages. usage: td_run.py static|child ..."""
import json, os, subprocess, sys, time
from datetime import datetime, timezone
import numpy as np
import openmc
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import c5g7
THREADS = int(os.environ.get('OMP_NUM_THREADS', '24'))


def stamp(stage, event, **kw):
    f = os.path.join(HERE, 'timeline.json')
    tl = json.load(open(f)) if os.path.exists(f) else []
    tl.append(dict(stage=stage, event=event, utc=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), **kw))
    json.dump(tl, open(f, 'w'), indent=1)


def static(name, particles, batches, inactive, ic=0, seed=1, ifp=False, tallies=True, **kw):
    """Eigenvalue run; returns statepoint path."""
    d = os.path.join(HERE, name); sp = os.path.join(d, f'statepoint.{batches}.h5')
    if os.path.exists(sp):
        return sp
    m = c5g7.build(d, **kw); s = m.settings
    s.particles, s.batches, s.inactive, s.seed = particles, batches, inactive, seed
    fuel = openmc.CellFilter(m.fuel_cells)
    t1 = openmc.Tally(name='F'); t1.filters = [fuel]; t1.scores = ['fission']
    t2 = openmc.Tally(name='n'); t2.scores = ['inverse-velocity', 'nu-fission', 'fission']
    ts = [t1, t2]
    if ifp:
        s.ifp_n_generation = 10
        t = openmc.Tally(name='ifp'); t.scores = ['ifp-time-numerator', 'ifp-beta-numerator', 'ifp-denominator']
        tb = openmc.Tally(name='ifpg'); tb.filters = [openmc.DelayedGroupFilter(list(range(1, 9)))]
        tb.scores = ['ifp-beta-numerator']; ts += [t, tb]
    if ic:
        s.dynamic = {'particles': ic, 'precursors': ic}
    m.tallies = openmc.Tallies(ts if tallies else [])
    m.export_to_model_xml(os.path.join(d, 'model.xml'))
    stamp(name, 'start', particles=particles, batches=batches); t = time.time()
    r = subprocess.run(['openmc', '-s', str(THREADS)], cwd=d, stdout=open(d + '/out.txt', 'w'), stderr=subprocess.STDOUT)
    stamp(name, 'end', wall_s=round(time.time() - t, 1), returncode=r.returncode)
    return sp


def summary(sp):
    s = openmc.StatePoint(sp); out = {'k': [s.keff.n, s.keff.s]}
    if s.tallies:
        F = s.get_tally(name='F').mean.sum()
        out['F0_per_n'] = float(F / s.get_tally(name='n').get_values(scores=['inverse-velocity']).sum())
    try:
        t = s.get_tally(name='ifp'); v = lambda q, w='mean': t.get_values(scores=[q], value=w).ravel()[0]
        nt, nb, de = v('ifp-time-numerator'), v('ifp-beta-numerator'), v('ifp-denominator')
        out['beta'] = [nb / de, nb / de * np.hypot(v('ifp-beta-numerator', 'std_dev') / nb, v('ifp-denominator', 'std_dev') / de)]
        out['Lambda'] = [nt / de, nt / de * np.hypot(v('ifp-time-numerator', 'std_dev') / nt, v('ifp-denominator', 'std_dev') / de)]
        out['beta_i'] = (s.get_tally(name='ifpg').mean.ravel() / de).tolist()
    except LookupError:
        pass
    return out


def child(cfg):
    import openmc.lib
    openmc.lib.init(['-s', str(THREADS)])
    C = {c.name: c for c in openmc.lib.cells.values()}
    M = {m.name: m for m in openmc.lib.materials.values()}
    lev, t = cfg['level_of_step'], cfg['targets']

    def before(step, t0, t1):
        for n in t:
            C[n].fill = M[lev[step]]
    openmc.lib.run_dynamic(before_step=before)
    openmc.lib.finalize()


if __name__ == '__main__' and 'ipykernel' not in sys.modules:
    if sys.argv[1] == 'child':
        child(json.load(open('case.json')))
    elif sys.argv[1] == 'speed':
        for nm, k3 in (('speed2d', False), ('speed3d', True)):
            sp = static(nm, 200000, 80, 40, ic=200000, ifp=(nm == 'speed2d'), three_d=k3)
            print(nm, summary(sp))
