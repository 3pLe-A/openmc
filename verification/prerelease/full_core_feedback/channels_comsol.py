"""All fuel channels in one COMSOL model (plane component, x = radius,
y = channel index * DY). Cylindrical geometry: k, rho*cp, Q and h are multiplied
by r. Conductivity along y is zero, and the source is piecewise linear in y with
its nodes on the mesh lines y_j, so every mesh line is an independent pin.

State handling as in feedback/comsol_backend.py: a stationary study and two
time-dependent studies used alternately."""
import sys, time
import numpy as np
import channels_fd as cf
DY = 1e-4


class ComsolChannels:
    def __init__(self, nch, cores=8, mph_file='channels.mph', nf=12, ng=1, nc=2, rtol='1e-4'):
        import mph
        t = time.time(); self.client = mph.start(cores=int(cores)); self.start_wall_s = time.time() - t
        self.version = self.client.version; self.nch, self.mph_file = nch, mph_file
        self.model = self.client.create('channels'); j = self.java = self.model.java
        p = j.param()
        for k in ('R_F', 'R_CI', 'R_CO', 'K_F', 'RHO_F', 'CP_F', 'K_G', 'K_C', 'RHO_C', 'CP_C', 'H_COOL', 'T_COOL'):
            p.set(k, repr(float(getattr(cf, k))))
        p.set('dt', '1e-3'); p.set('DY', repr(DY)); p.set('LY', repr(DY * (nch - 1)))
        c = j.component().create('comp1', True); g = c.geom().create('geom1', 2)
        for i, (a, b) in enumerate([('0', 'R_F'), ('R_F', 'R_CI'), ('R_CI', 'R_CO')]):
            r = g.create(f'r{i+1}', 'Rectangle'); r.set('pos', [a, '0']); r.set('size', [f'{b}-({a})', 'LY'])
        g.run()
        f = self.q = j.func().create('q_tab', 'Interpolation')
        f.set('funcname', 'qlin'); f.set('source', 'table'); f.set('interp', 'linear'); f.set('extrap', 'const')
        self._power(np.full(nch, 1.8e4))
        for tag, d, k, rho, cp in [('mf', 1, 'K_F', 'RHO_F', 'CP_F'), ('mg', 2, 'K_G', '1', '1'), ('mc', 3, 'K_C', 'RHO_C', 'CP_C')]:
            m = c.material().create(tag, 'Common'); m.selection().set([d]); pg = m.propertyGroup('def')
            z = '0'
            pg.set('thermalconductivity', [f'{k}*x/R_F', z, z, z, z, z, z, z, z])
            pg.set('density', [rho]); pg.set('heatcapacity', [f'{cp}*x/R_F'])
        ht = c.physics().create('ht', 'HeatTransfer', 'geom1')
        hs = ht.create('hs1', 'HeatSource', 2); hs.selection().set([1]); hs.set('Q0', 'qlin(y/DY)/(pi*R_F^2)*x/R_F')
        hf = ht.create('hf1', 'HeatFluxBoundary', 1)
        sel = c.selection().create('outer', 'Box'); sel.set('entitydim', '1')
        sel.set('xmin', 'R_CO*0.9999'); sel.set('xmax', 'R_CO*1.0001'); sel.set('condition', 'inside')
        hf.selection().named('outer'); hf.set('HeatFluxType', 'ConvectiveHeatFlux')
        hf.set('h', 'H_COOL*R_CO/R_F'); hf.set('Text', 'T_COOL')
        ht.feature('init1').set('Tinit', 'T_COOL'); ht.prop('ShapeProperty').set('order_temperature', '2')
        me = c.mesh().create('mesh1'); mp = me.create('map1', 'Map')
        eps = 1e-3
        def dist(tag, x0, x1, y0, y1, n):
            s = c.selection().create('s' + tag, 'Box'); s.set('entitydim', '1'); s.set('condition', 'inside')
            for a, b in zip(('xmin', 'xmax', 'ymin', 'ymax'), (x0, x1, y0, y1)): s.set(a, b)
            d = mp.create(tag, 'Distribution'); d.selection().named('s' + tag); d.set('numelem', str(n))
        e = f'{eps}[1]*R_F'
        for i, (a, b, n) in enumerate([('0', 'R_F', nf), ('R_F', 'R_CI', ng), ('R_CI', 'R_CO', nc)]):
            dist(f'dr{i}', f'{a}-{e}', f'{b}+{e}', f'-{e}', e, n)
        dist('dy', f'-{e}', e, f'-{e}', f'LY+{e}', nch - 1)
        me.run()
        self.nel = int(me.getNumElem('quad'))
        assert self.nel == (nf + ng + nc) * (nch - 1), self.nel
        j.study().create('std_ss').create('stat', 'Stationary')
        for tag in ('std_A', 'std_B'):
            td = j.study().create(tag).create('time', 'Transient'); td.set('tlist', '0 dt')
            td.set('rtolactive', True); td.set('rtol', rtol)
        j.study('std_ss').run()
        for tag in ('std_A', 'std_B'):
            self._init(tag, 'std_ss'); j.study(tag).run()
        sol = {str(j.sol(t).study()): str(t) for t in j.sol().tags()}
        self.dset = {}
        for t in j.result().dataset().tags():
            try: s = str(j.result().dataset(t).getString('solution'))
            except Exception: continue
            for st, so in sol.items():
                if so == s: self.dset[st] = str(t)
        # nodes of the quadratic elements in the pellet: exact Simpson rule for r*T
        r = np.linspace(0, cf.R_F, 2 * nf + 1); w = np.tile([2., 4.], nf + 1)[:2 * nf + 1]; w[0] = w[-1] = 1
        w[1::2] = 4.; w[2:-1:2] = 2.
        self.w = w * r / (w @ r); y = np.arange(nch) * DY
        X, Y = np.meshgrid(r, y, indexing='ij'); self.xy = [X.ravel().tolist(), Y.ravel().tolist()]; self.shape = X.shape
        self.last = None

    def _power(self, q):
        self.q.set('table', [[repr(float(i)), repr(float(v))] for i, v in enumerate(q)])

    def _init(self, study, src):
        td = self.java.study(study).feature('time')
        td.set('useinitsol', 'on'); td.set('initmethod', 'sol'); td.set('initstudy', src); td.set('solnum', 'last')

    def _eval(self):
        num = self.java.result().numerical()
        ip = num.create('ip', 'Interp') if 'ip' not in [str(t) for t in num.tags()] else self.java.result().numerical('ip')
        ip.set('expr', ['T']); ip.setInterpolationCoordinates(self.xy); ip.set('data', self.dset[self.last])
        v = np.array(ip.getData(0) if False else ip.getReal(), dtype=float)
        n = self.shape[0] * self.shape[1]
        v = v.reshape(n, -1)[:, -1] if v.shape[0] == n else v.reshape(-1, n)[-1]
        self.T = v.reshape(self.shape); self.Tavg = self.w @ self.T

    def reset(self, q):
        self._power(q); self.java.study('std_ss').run(); self.last = 'std_ss'; self._eval()

    def advance(self, dt, q):
        nxt = 'std_A' if self.last != 'std_A' else 'std_B'
        self._power(q); self.java.param().set('dt', repr(float(dt))); self._init(nxt, self.last)
        self.java.study(nxt).run(); self.last = nxt; self._eval()

    def fuel_avg(self): return self.Tavg

    def close(self):
        try: self.model.save(self.mph_file)
        except Exception as e: print('save failed:', e)
        try: self.client.clear()
        except Exception: pass
