"""fine.py SEED ACTIVE : rods-out static run, fission matrices with 2x2, 3x3, 5x5 regions per assembly (one axial layer)."""
import json, os, subprocess, sys, numpy as np, openmc, core
from gap import H, OLD, TB, TE, INACT, stamp
seed, active = map(int, sys.argv[1:3]); name = f'fine_out_s{seed}'; d = f'{H}/eig/{name}'; os.makedirs(d)
m, _ = core.beavrs(8, tip_bank=TB, tip_eject=TE); s = m.settings; s.particles, s.batches, s.inactive, s.seed = 200000, INACT + active, INACT, seed; s.sourcepoint = {'write': False}
s.source = openmc.FileSource(OLD + '/eig/k1/statepoint.1240.h5'); ts = []; D = (2, 3, 5)
import eig
a = openmc.Tally(tally_id=1, name='P'); a.filters = eig.region_filters(m); a.scores = ['fission']; ts.append(a)
for n in D:
    me = core.region_mesh(1); me.dimension = (15 * n, 15 * n, 1); born = openmc.MeshBornFilter(me)
    b = openmc.Tally(name=f'F{n}'); b.filters = [born, openmc.MeshFilter(me)]; b.scores = ['nu-fission', 'delayed-nu-fission', 'fission']; b.estimator = 'collision'
    c = openmc.Tally(name=f'l{n}'); c.filters = [born]; c.scores = ['inverse-velocity']; ts += [b, c]
m.tallies = openmc.Tallies(ts); m.export_to_model_xml(d + '/model.xml'); json.dump({'T': np.load(OLD + '/T0.npy').tolist()}, open(d + '/cfg.json', 'w')); stamp(name, 'start', active=active)
subprocess.run([sys.executable, '-W', 'ignore', H + '/eig.py', 'child'], cwd=d, stdout=open(d + '/out.txt', 'w'), stderr=subprocess.STDOUT, check=True)
sp = openmc.StatePoint(f'{d}/statepoint.{INACT + active}.h5')
for n in D:
    N = (15 * n)**2; x = sp.get_tally(name=f'F{n}').mean.reshape(N, N, 3); np.savez_compressed(f'{d}/fm{n}.npz', nu=x[..., 0], nud=x[..., 1], fis=x[..., 2], life=sp.get_tally(name=f'l{n}').mean.ravel(), k=[sp.keff.n, sp.keff.s], fuelled=np.where(x[..., 0].sum(0) > 0)[0]); del x
stamp(name, 'end', k=[sp.keff.n, sp.keff.s]); print(name, sp.keff, flush=True)
