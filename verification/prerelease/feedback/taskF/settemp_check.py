"""Does set_temperature with the same value change anything? (side finding of D)"""
import json, os, struct, sys, subprocess
import numpy as np
D = os.path.expandvars('$OPENMC_TD_ROOT/prerelease/feedback')
sys.path.insert(0, D)
import d_feedback as d

mode = sys.argv[1] if len(sys.argv) > 1 else 'driver'
if mode == 'driver':
    eg = json.load(open(os.path.join(D, 'eigen.json')))
    m = d.transient_model(eg, 2)
    m.settings.particles = 500
    m.settings.dynamic = dict(m.settings.dynamic, times=d.TIMES[:5], particles=500, precursors=500)
    m.export_to_model_xml('model.xml')
    import xml.etree.ElementTree as ET
    txt = open('model.xml').read()
    i = txt.find('<cell id="1"')
    print('XML cell 1:', txt[i:i + 160].replace('\n', ' '))
    print('tf0() =', repr(d.tf0()))
    for v in ('none', 'same_get', 'tf0'):
        out = subprocess.run([sys.executable, os.path.abspath(__file__), v],
                             capture_output=True, text=True)
        print(out.stdout.strip()[-600:])
        if out.returncode: print(out.stderr[-2000:])
    import h5py
    A = {v: h5py.File(f'dyn_{v}.h5')['results'][()] for v in ('none', 'same_get', 'tf0')}
    cols = h5py.File('dyn_none.h5').attrs['columns']
    cols = (cols.decode() if isinstance(cols, bytes) else cols).split()
    keep = [j for j, c in enumerate(cols) if c not in ('wall_time', 'fission_rate', 'nu_fission_rate', 'neutron_density')]
    for v in ('same_get', 'tf0'):
        print(f'{v} vs none: exact columns bitwise equal = {np.array_equal(A[v][..., keep], A["none"][..., keep])}; '
              f'max rel diff (all but wall) = {np.max(np.abs(np.delete(A[v], cols.index("wall_time"), 2) - np.delete(A["none"], cols.index("wall_time"), 2)) / np.maximum(np.abs(np.delete(A["none"], cols.index("wall_time"), 2)), 1e-300)):.3e}')
else:
    import openmc.lib
    openmc.lib.init(['-s', '2'])
    cell = openmc.lib.cells[1]
    T_xml = cell.get_temperature()
    log = {'T_xml': T_xml, 'T_xml_hex': float(T_xml).hex()}
    def before_step(s, t0, t1):
        if mode == 'same_get':
            T = cell.get_temperature(); cell.set_temperature(T)
        elif mode == 'tf0':
            cell.set_temperature(d.tf0())
        log.setdefault('T_after', []).append(float(cell.get_temperature()).hex())
    openmc.lib.run_dynamic(before_step=before_step)
    openmc.lib.finalize()
    os.replace('dynamic.h5', f'dyn_{mode}.h5')
    print(mode, 'T_xml', log['T_xml'], log['T_xml_hex'], 'T after set (hex, per step, unique):',
          sorted(set(log.get('T_after', []))), 'tf0 hex', d.tf0().hex())
