"""Eigenvalue runs with a regional fuel-temperature field (through openmc.lib).
run(name, T, ...) -> dict(k, F per region, F0_per_n, beta, Lambda)."""
import json, os, subprocess, sys
import numpy as np, openmc, core
H = os.path.dirname(os.path.abspath(__file__)); NZ = 8; NC = NZ * core.NX**2


def region_filters(m):
    # fuel materials first: flights outside fuel are then never traced through the mesh
    fuel = [x for x in m.geometry.get_all_materials().values() if 'Fuel' in x.name]
    return [openmc.MaterialFilter(fuel), openmc.MeshFilter(core.region_mesh(NZ))]


def child():
    import openmc.lib as L
    from coupled import Regions
    c = json.load(open('cfg.json')); L.init(['-s', os.environ.get('OMP_NUM_THREADS', '24')])
    R = Regions(NZ); R.comm = None; R.map_cells()
    np.savez('map.npz', fuelled=R.fuelled, npins=R.npins)
    if c['T'] is not None: R.set_T(np.array(c['T']) * np.ones(len(R.fuelled)))
    L.run(); L.finalize()


def run(name, T, tips, particles=100000, batches=160, inactive=60, ic=0, ifp=False, seed=1, src=None):
    d = f'{H}/eig/{name}'; f = d + '/result.npz'
    if os.path.exists(f): return dict(np.load(f))
    os.makedirs(d, exist_ok=True); m, _ = core.beavrs(NZ, tip_bank=tips[0], tip_eject=tips[1]); s = m.settings
    s.particles, s.batches, s.inactive, s.seed = particles, batches, inactive, seed; s.sourcepoint = {'write': True}
    if src: s.source = openmc.FileSource(src)
    t = openmc.Tally(tally_id=1, name='P'); t.filters = region_filters(m); t.scores = ['fission']
    n = openmc.Tally(name='n'); n.scores = ['inverse-velocity', 'fission']; ts = [t, n]
    if ifp:
        s.ifp_n_generation = 10
        a = openmc.Tally(name='ifp'); a.scores = ['ifp-time-numerator', 'ifp-beta-numerator', 'ifp-denominator']
        b = openmc.Tally(name='ifpg'); b.filters = [openmc.DelayedGroupFilter(list(range(1, 7)))]; b.scores = ['ifp-beta-numerator']
        l = openmc.Tally(name='lam'); l.filters = [openmc.DelayedGroupFilter(list(range(1, 7)))]; l.scores = ['delayed-nu-fission', 'decay-rate']; ts += [a, b, l]
    if ic: s.dynamic = {'particles': ic, 'precursors': ic}
    m.tallies = openmc.Tallies(ts); m.export_to_model_xml(d + '/model.xml')
    json.dump({'T': None if T is None else np.asarray(T).tolist()}, open(d + '/cfg.json', 'w'))
    subprocess.run([sys.executable, '-W', 'ignore', H + '/eig.py', 'child'], cwd=d, stdout=open(d + '/out.txt', 'w'), stderr=subprocess.STDOUT, check=True)
    sp = openmc.StatePoint(f'{d}/statepoint.{batches}.h5'); mp = np.load(d + '/map.npz'); P = sp.get_tally(name='P'); n = sp.get_tally(name='n')
    o = dict(k=[sp.keff.n, sp.keff.s], P=P.mean.reshape(-1, NC).sum(0)[mp['fuelled']], Ps=np.sqrt((P.std_dev**2).reshape(-1, NC).sum(0))[mp['fuelled']], fuelled=mp['fuelled'], npins=mp['npins'],
             F0=n.get_values(scores=['fission']).item() / n.get_values(scores=['inverse-velocity']).item())
    if ifp:
        v = lambda t, q, w='mean': sp.get_tally(name=t).get_values(scores=[q], value=w).ravel()
        de = v('ifp', 'ifp-denominator')[0]; nb, nt = v('ifp', 'ifp-beta-numerator')[0], v('ifp', 'ifp-time-numerator')[0]; rs = v('ifp', 'ifp-denominator', 'std_dev')[0] / de
        o.update(beta=[nb / de, nb / de * np.hypot(v('ifp', 'ifp-beta-numerator', 'std_dev')[0] / nb, rs)], Lambda=[nt / de, nt / de * np.hypot(v('ifp', 'ifp-time-numerator', 'std_dev')[0] / nt, rs)],
                 beta_i=v('ifpg', 'ifp-beta-numerator') / de, lam_i=v('lam', 'decay-rate') / v('lam', 'delayed-nu-fission'))
    np.savez(f, **o); return dict(np.load(f))


if __name__ == '__main__' and sys.argv[1:] == ['child']: child()
