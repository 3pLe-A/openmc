"""C5G7-TD model (2D and 3D) for OpenMC multigroup, data from specification v1.6
(Appendix A of INL/EXT-16-39723), read from data_v16.json (not included, see README.md)."""
import json, os
import numpy as np
import openmc

HERE = os.path.dirname(os.path.abspath(__file__))
_f = os.environ.get('C5G7TD_DATA', os.path.join(HERE, 'data_v16.json'))
if not os.path.exists(_f):
    raise SystemExit('C5G7-TD data file not found. It is not distributed here; README.md explains how to make it.')
_d = json.load(open(_f))['spec']
D = {k: ({a: np.array(b) for a, b in v.items()} if isinstance(v, dict) else np.array(v))
     for k, v in _d.items()}
FUELS = ['uo2', 'mox43', 'mox7', 'mox87']
GROUPS = openmc.mgxs.EnergyGroups([0.0, 0.13, 0.63, 4.1, 55.6, 9.2e3, 1.36e6, 1.0e7])
PITCH, R, HCORE, HREFL = 1.26, 0.54, 128.52, 21.42
W = 17 * PITCH


def xs(name, base, mix=None, f=0.0, scale=1.0, prompt_only=False, alpha=0.0):
    """XSdata of material `base`; mix/f: linear mixture (1-f)*base + f*mix (spec
    eq. 1-3; 1/v is mixed with the same weights); scale: density factor;
    alpha: extra 1/v absorber [1/s] (generation-time calculation)."""
    b = D[base]
    g = lambda k: b[k] if mix is None else (1 - f) * b[k] + f * D[mix][k]
    iv = 1 / D['v'][base]
    if mix is not None:
        iv = (1 - f) * iv + f / D['v'][mix]
    sc, ab = scale * g('scatter'), scale * g('absorption') + alpha * iv
    x = openmc.XSdata(name, GROUPS, num_delayed_groups=8)
    x.order = 0
    x.set_total(ab + sc.sum(1))      # consistent with the rounded tables (<2e-5)
    x.set_absorption(ab)
    x.set_scatter_matrix(sc[:, :, None])
    x.set_inverse_velocity(iv)
    if 'fission' in b:
        j = FUELS.index(base) if base in FUELS else 0   # fission chamber: UO2 data
        beta, cd = D['beta'][:, j], np.zeros((8, 7))
        cd[:, :3] = D['chi_d'][j].T
        cd /= cd.sum(1, keepdims=True)
        chi = b['chi'] / b['chi'].sum()
        # tables give the CUMULATIVE spectrum (App. IV): remove the delayed part
        cp = (chi - beta @ cd) / (1 - beta.sum())
        assert cp.min() >= 0
        nsf = b['nu'] * b['fission']
        x.set_fission(b['fission'])
        x.set_prompt_nu_fission((1 - beta.sum()) * nsf)
        x.set_delayed_nu_fission((0 if prompt_only else 1) * np.outer(beta, nsf))
        x.set_chi_prompt(cp / cp.sum())
        x.set_chi_delayed(cd)
        x.set_decay_rate(D['lam'][:, j])
    return x


GT = [(2,5),(2,8),(2,11),(3,3),(3,13),(5,2),(5,5),(5,8),(5,11),(5,14),(8,2),(8,5),
      (8,11),(8,14),(11,2),(11,5),(11,8),(11,11),(11,14),(13,3),(13,13),(14,5),(14,8),(14,11)]


def _mox(i, j):
    if i in (0, 16) or j in (0, 16):
        return 'mox43'
    a, b = min(i, 16 - i), min(j, 16 - j)
    inner = a >= 3 and b >= 3 and a + b >= 8
    return 'mox87' if inner else 'mox7'


def build(d, rod_levels=(), banks=(), mod_levels=(), mod_nominal=1.0, rod0=0.0,
          prompt_only=False, alpha=0.0, three_d=False, rod_z=None):
    """Write model files into directory d and return the openmc.Model.

    rod_levels: rod fractions available during the transient (materials
    'rod_k'); mod_levels: moderator density factors ('mod_k'). They are held in
    dummy cells outside the core so that their macroscopic data are loaded.
    rod0: constant rod fraction of `banks`; mod_nominal: constant core-moderator
    density factor (static cases). three_d: 3D core, rods of bank b with tips at
    rod_z[b] (active fuel 0..HCORE)."""
    os.makedirs(d, exist_ok=True)
    openmc.reset_auto_ids()     # same material IDs in every build (needed by the IC file)
    lib, mats, m = [], [], {}

    def add(name, *a, **k):
        lib.append(xs(name, *a, prompt_only=prompt_only, alpha=alpha, **k))
        mt = openmc.Material(name=name)
        mt.set_density('macro', 1.0)
        mt.add_macroscopic(name)
        mats.append(mt)
        m[name] = mt
        return mt
    for n in FUELS + ['fc', 'gt', 'cr', 'mod']:
        add(n, n)
    add('mod_core', 'mod', scale=mod_nominal)
    for b in range(1, 5):       # static mixture of the selected banks
        add(f'gt{b}', 'gt', mix='cr', f=rod0 if b in banks else 0.0)
    dummies = [add(f'rod_{k}', 'gt', mix='cr', f=f) for k, f in enumerate(rod_levels)]
    dummies += [add(f'mod_{k}', 'mod', scale=s) for k, s in enumerate(mod_levels)]
    cyl = openmc.ZCylinder(r=R)
    if three_d:
        ztop = openmc.ZPlane(HCORE)
        tip0 = openmc.ZPlane(0.0)
    cells = {}

    def pin(name, inner):
        if not three_d:
            cs = [openmc.Cell(name=name, fill=m[inner], region=-cyl)]
        elif name.startswith('bank'):
            # moving rod: a universe split at its own z = 0 plane, shifted to the
            # tip position (openmc.lib: cells[...].translation = (0, 0, z_tip))
            u = openmc.Universe(cells=[openmc.Cell(name=name + '_gt', fill=m['gt'], region=-tip0),
                                       openmc.Cell(name=name + '_rod', fill=m['cr'], region=+tip0)])
            cs = [openmc.Cell(name=name, fill=u, region=-cyl)]
            cs[0].translation = (0.0, 0.0, float((rod_z or {}).get(int(name[4]), HCORE)))
        elif name == 'fc':      # chamber also modelled in the top reflector (spec 2.3.1)
            cs = [openmc.Cell(name=name, fill=m['fc'], region=-cyl)]
        else:
            cs = [openmc.Cell(name=name, fill=m[inner], region=-cyl & -ztop),
                  openmc.Cell(name=name + '_top', fill=m['mod'], region=-cyl & +ztop)]
        cs.append(openmc.Cell(name='modcore_' + name, fill=m['mod_core'], region=+cyl))
        for c in cs:
            cells[c.name] = c
        return openmc.Universe(cells=cs)
    pins = {n: pin(n, n) for n in FUELS + ['fc']}
    rods = {b: pin(f'bank{b}', f'gt{b}') for b in range(1, 5)}

    def assembly(b, mox):
        lat = openmc.RectLattice(name=f'asm{b}')
        lat.pitch, lat.lower_left = (PITCH, PITCH), (-W / 2, -W / 2)
        u = [[pins[_mox(i, j)] if mox else pins['uo2'] for j in range(17)] for i in range(17)]
        for i, j in GT:
            u[i][j] = rods[b]
        u[8][8] = pins['fc']
        lat.universes = u
        return lat
    x = [openmc.XPlane(v) for v in (0, W, 2 * W, 3 * W)]
    y = [openmc.YPlane(v) for v in (-3 * W, -2 * W, -W, 0)]
    x[0].boundary_type = y[3].boundary_type = 'reflective'
    x[3].boundary_type = y[0].boundary_type = 'vacuum'
    zr = zall = None
    if three_d:
        z = [openmc.ZPlane(-HREFL, boundary_type='vacuum'), openmc.ZPlane(0.0),
             openmc.ZPlane(HCORE + HREFL, boundary_type='vacuum')]
        zr, zall = +z[1] & -z[2], +z[0] & -z[2]
    a = lambda r, q: r if q is None else r & q
    root = []
    for b, (ix, iy, mox) in {1: (0, 2, 0), 2: (1, 2, 1), 3: (0, 1, 1), 4: (1, 1, 0)}.items():
        c = openmc.Cell(name=f'assembly{b}', fill=assembly(b, mox),
                        region=a(+x[ix] & -x[ix + 1] & +y[iy] & -y[iy + 1], zr))
        c.translation = ((ix + .5) * W, (iy - 2.5) * W, 0)
        root.append(c)
    root.append(openmc.Cell(name='refl_e', fill=m['mod'], region=a(+x[2] & -x[3] & +y[0] & -y[3], zr)))
    root.append(openmc.Cell(name='refl_s', fill=m['mod'], region=a(+x[0] & -x[2] & +y[0] & -y[1], zr)))
    if three_d:
        root.append(openmc.Cell(name='refl_bot', fill=m['mod'],
                                region=+x[0] & -x[3] & +y[0] & -y[3] & +z[0] & -z[1]))
    for k, mt in enumerate(dummies):    # unreachable, beyond the vacuum boundary
        root.append(openmc.Cell(name=f'dummy{k}', fill=mt, region=-openmc.Sphere(x0=1e3 + 3 * k, r=1)))
    ml = openmc.MGXSLibrary(GROUPS, 8)
    ml.add_xsdatas(lib)
    path = os.path.abspath(os.path.join(d, 'mgxs.h5'))
    ml.export_to_hdf5(path)
    mm = openmc.Materials(mats)
    mm.cross_sections = path
    s = openmc.Settings()
    s.energy_mode = 'multi-group'
    s.output = {'tallies': False}
    zlo, zhi = (0, HCORE) if three_d else (-0.5, 0.5)
    s.source = openmc.IndependentSource(space=openmc.stats.Box((0, -2 * W, zlo), (2 * W, 0, zhi)),
                                        energy=openmc.stats.Discrete([2e6], [1.0]),
                                        constraints={'fissionable': True})
    mdl = openmc.Model(openmc.Geometry(root), mm, s)
    mdl.fuel_cells = [cells[n] for n in FUELS]
    mdl.assembly_cells = root[:4]
    mdl.bank_cells = {b: cells[f'bank{b}'] for b in range(1, 5)}
    mdl.modcore_cells = [c for n, c in cells.items() if n.startswith('modcore_')]
    return mdl
