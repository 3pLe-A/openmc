"""Trivial COMSOL check through MPh: steady conduction in a solid cylinder
(2-D axisymmetric) with a uniform heat source and a fixed surface
temperature vs. T(r) = Ts + q (R^2 - r^2) / (4 k)."""
import json
import time

import numpy as np
import mph

t0 = time.time()
client = mph.start(cores=2)
out = {'comsol_version': client.version, 'cores': client.cores,
       'start_wall_s': time.time() - t0}
print('COMSOL', client.version, 'cores', client.cores, 'start',
      round(out['start_wall_s'], 1), 's', flush=True)
R, H, k, q, Ts = 0.4096e-2, 0.01, 3.0, 3.0e8, 600.0
model = client.create('check')
j = model.java
comp = j.component().create('comp1', True)
g = comp.geom().create('geom1', 2)
g.axisymmetric(True)
r = g.create('r1', 'Rectangle')
r.set('size', [str(R), str(H)])
g.run()
mat = comp.material().create('mat1', 'Common')
pg = mat.propertyGroup('def')
pg.set('thermalconductivity', [str(k)])
pg.set('density', ['10300'])
pg.set('heatcapacity', ['300'])
ht = comp.physics().create('ht', 'HeatTransfer', 'geom1')
hs = ht.create('hs1', 'HeatSource', 2)
hs.selection().all()
hs.set('Q0', str(q))
tb = ht.create('temp1', 'TemperatureBoundary', 1)
tb.selection().set([4])          # rectangle boundary 4: r = R
tb.set('T0', str(Ts))
mesh = comp.mesh().create('mesh1')
mesh.autoMeshSize(2)
mesh.run()
std = j.study().create('std1')
std.create('stat', 'Stationary')
t1 = time.time()
std.run()
out['solve_wall_s'] = time.time() - t1
rr, TT = model.evaluate(['r', 'T'])
rr, TT = np.asarray(rr).ravel(), np.asarray(TT).ravel()
exact = Ts + q * (R**2 - rr**2) / (4 * k)
out.update({'nodes': int(rr.size), 'T_axis': float(TT[np.argmin(rr)]),
            'T_axis_exact': Ts + q * R**2 / (4 * k),
            'max_abs_err_K': float(np.max(np.abs(TT - exact)))})
print(json.dumps(out, indent=1), flush=True)
json.dump(out, open('comsol_check.json', 'w'), indent=1)
client.remove(model)
print('total', round(time.time() - t0, 1), 's')
