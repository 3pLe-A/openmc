"""Full-core dynamic Monte Carlo with regional fuel-temperature feedback.

child(cfg): one replica set, run as `python coupled.py child` (or with mpirun)
in a directory with model.xml and cfg.json.
Region = assembly x axial layer (mesh tally of the fission rate). After every
census step rank 0 takes the running tally value, subtracts the value before
the step, divides by dt and by the initial neutron weight, and so has the
step-averaged regional fission rate in the same unit as the driver's
`fission_rate` column. The thermal model is advanced over the step with this
power; the new regional fuel temperatures are set before the next step."""
import json, os, sys, time
import numpy as np
from ctypes import c_int32, c_double, byref
import core
FC = 1.0


class Regions:
    """running regional tally -> step rates; region temperatures -> cells"""
    def __init__(self, nz, tally_id=1):
        import openmc.lib as L
        self.L, self.nz, self.tid = L, nz, tally_id
        try:
            from mpi4py import MPI
            self.comm = MPI.COMM_WORLD
        except ImportError:
            self.comm = None
        self.rank = self.comm.rank if self.comm else 0
        self.ncell = nz * core.NX**2

    def map_cells(self):
        """fuel cell instances of every region (find_cell at each pin centre)"""
        L, P, p = self.L, core.PITCH, 1.25984
        z = core.Z0 + (np.arange(self.nz) + .5) * (core.Z1 - core.Z0) / self.nz
        cid, ins, reg = [], [], []
        for iy in range(core.NX):
            for ix in range(core.NX):
                x0, y0 = (ix - 7) * P, (iy - 7) * P
                try:
                    if 'Water' in str(L.find_cell((x0 + p, y0 + p, z[0]))[0].fill.name): continue
                except Exception: continue
                for a in range(-8, 9):
                    for b in range(-8, 9):
                        c, k = L.find_cell((x0 + a * p, y0 + b * p, z[0]))
                        if not c.name.startswith('FUEL'): continue
                        for l in range(self.nz):
                            c, k = L.find_cell((x0 + a * p, y0 + b * p, z[l]))
                            assert c.name.startswith('FUEL')
                            cid.append(c._index); ins.append(k); reg.append(l * core.NX**2 + iy * core.NX + ix)
        self.cid, self.ins, self.reg = map(np.array, (cid, ins, reg))
        self.fuelled = np.unique(self.reg); self.pos = np.searchsorted(self.fuelled, self.reg)
        self.npins = np.bincount(self.pos)
        self._c = [(int(c), byref(c_int32(int(i)))) for c, i in zip(self.cid, self.ins)]

    def set_T(self, T):
        """T: one value per fuelled region"""
        if self.comm: T = self.comm.bcast(T, root=0)
        v = np.clip(T, 294., 2499.)[self.pos]; f = self.L._dll.openmc_cell_set_temperature
        for (c, i), t in zip(self._c, v.tolist()):
            f(c, c_double(t), i, False)

    def start(self):
        self.prev = np.zeros(self.ncell)

    def step_rate(self, dt, W0):
        x = self.L.tallies[self.tid].results[:, 0, 0].reshape(-1, self.ncell).sum(0)      # running value of this replica, this rank
        if self.comm: x = self.comm.reduce(x, root=0)
        if self.rank: return None
        r = (x - self.prev) / dt / W0; self.prev = x
        return r


def child():
    import openmc.lib as L
    c = json.load(open('cfg.json')); nz = c['nz']
    args = ['-s', os.environ.get('OMP_NUM_THREADS', '24')]
    try:
        from mpi4py import MPI
        L.init(args, intracomm=MPI.COMM_WORLD)
    except ImportError:
        L.init(args)
    R = Regions(nz); t = time.time(); R.map_cells(); say = R.rank == 0
    if say: print('regions', len(R.fuelled), 'pin segments', len(R.cid), 'map', round(time.time() - t, 1), 's', flush=True)
    rod = [x for x in L.cells.values() if x.name.startswith('rodE')]; assert len(rod) == len(core.EJECT)
    q0 = np.array(c['q0']); T0 = np.array(c['T0']); F0 = c['F0']; dtimes = np.diff(c['times']); n = len(dtimes)
    mode = c['mode']; th = None      # 'off' | 'space' | 'mean'
    if say:
        if c['thermal'] == 'fd':
            import channels_fd; th = channels_fd.Channels(nf=20, ng=1, nc=4); step_kw = dict(nsub=10)
        else:
            import exchange_np; th = exchange_np.Client(c['xch']); step_kw = {}
    log = dict(F=[], T=[], P=[], t_set=[], t_th=[]); st = {}
    W0 = float(c['particles'])
    def before_replica(r):
        R.start(); st['T'] = T0.copy()
        if say:
            th.reset(q0); st['th0'] = th.fuel_avg()
            for k in ('F', 'T'): log[k].append([])
    def before(s, t0, t1):
        for x in rod: x.translation = (0., 0., c['tip_step'][s] - core.ZTIP0)
        t = time.time()
        if s == 0 or mode != 'off': R.set_T(st.get('T'))
        log['t_set'].append(time.time() - t)
    def after(s, t0, t1):
        f = R.step_rate(t1 - t0, W0)
        if not say: return
        g = f[R.fuelled]; log['F'][-1].append(f); t = time.time()
        # regional linear power: mean pin power of the region
        q = g / F0 * c['qtot'] / c['frac_norm']                          # W per region
        q = q / (R.npins * (core.Z1 - core.Z0) / nz * 1e-2)               # W/m per pin
        if mode == 'null_T': q = q0
        th.advance(t1 - t0, q, **step_kw); Tn = T0 + (th.fuel_avg() - st['th0'])
        if mode == 'mean':
            w = q0 * R.npins; Tn = T0 + float(((Tn - T0) * w).sum() / w.sum())
        st['T'] = Tn; log['T'][-1].append(th.fuel_avg()); log['t_th'].append(time.time() - t)
    res = L.run_dynamic(before_step=before, after_step=after, before_replica=before_replica)
    if say:
        F = np.array(log['F']); drv = res['fission_rate']
        np.savez_compressed('regions.npz', F=F, T=np.array(log['T']), fuelled=R.fuelled, driver=drv, times=c['times'], t_set=log['t_set'], t_th=log['t_th'])
        print('region sum / driver total - 1: max', abs(F.sum(-1) / drv - 1).max(), ' set_T', np.mean(log['t_set']), 's  thermal', np.mean(log['t_th']), 's', flush=True)
    L.finalize()


if __name__ == '__main__' and sys.argv[1:] == ['child']:
    child()
