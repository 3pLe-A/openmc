"""Full-core feedback model: BEAVRS (193 assemblies, continuous energy, ENDF/B-VII.1).

Geometry and materials are those of the BEAVRS model of the OpenMC performance
benchmark, with two changes: every fuel pellet is split into NZ axial layers
(one temperature per assembly and layer), and the control rods of bank D can be
moved. The two bank-D assemblies in EJECT (same side of the core) move separately."""
import os
import numpy as np
import openmc
XS = os.path.expandvars('$OPENMC_DATA/endfb-vii.1-hdf5/cross_sections.xml')
os.environ['OPENMC_CROSS_SECTIONS'] = XS
openmc.config['cross_sections'] = XS
BEAVRS = os.environ.get('BEAVRS_XML', 'beavrs.xml')   # beavrs.xml of the OpenMC performance benchmarks (not included)
Z0, Z1, PITCH, NX = 36.748, 402.508, 21.50364, 15
ZTIP0 = 376.90909            # bank-D rod bottom in the original model
EJECT = ((13, 13), (13, 5))  # lattice positions (row, column) of the withdrawn rods
T0 = 566.483                 # coolant (and original uniform) temperature [K]


def split_fuel(geom, nz, z0=Z0, z1=Z1):
    planes = [openmc.ZPlane(z) for z in np.linspace(z0, z1, nz + 1)[1:-1]]
    layer = {}
    for u in list(geom.get_all_universes().values()):
        for c in list(u.cells.values()):
            if isinstance(c.fill, openmc.Material) and 'Fuel' in (c.fill.name or ''):
                u.remove_cell(c)
                for k in range(nz):
                    r = c.region
                    if k > 0: r = r & +planes[k - 1]
                    if k < nz - 1: r = r & -planes[k]
                    n = openmc.Cell(name=f'FUEL L{k} {c.name}', fill=c.fill, region=r)
                    u.add_cell(n)
                    layer[n.id] = k
    return layer


def _rod_cells(u, seen=None):
    """cells below u whose filling universe is cut by the bank-D rod planes"""
    out, seen = [], set() if seen is None else seen
    if u.id in seen: return out
    seen.add(u.id)
    if isinstance(u, openmc.Lattice):
        for r in u.universes:
            for v in r: out += _rod_cells(v, seen)
        return out
    for c in u.cells.values():
        f = c.fill
        if isinstance(f, (openmc.Universe, openmc.Lattice)):
            if isinstance(f, openmc.Universe) and any(
                    isinstance(s, openmc.ZPlane) and abs(s.z0 - ZTIP0) < 1e-3
                    for x in f.cells.values() if x.region is not None for s in x.region.get_surfaces().values()):
                out.append(c)
            else:
                out += _rod_cells(f, seen)
    return out


def beavrs(nz=8, tip_bank=ZTIP0, tip_eject=None):
    """tip_bank / tip_eject: height of the rod bottoms [cm] (fuel Z0..Z1)."""
    m = openmc.Model.from_model_xml(BEAVRS)
    core = m.geometry.get_all_lattices()[762]
    un = [list(r) for r in core.universes]; ce = []
    for i, j in EJECT:
        assert _rod_cells(un[i][j])
        un[i][j] = un[i][j].clone(clone_materials=False, clone_regions=False)
        ce += _rod_cells(un[i][j])
    ids = {c.id for c in ce}
    # 1.6 / 2.4 % bank-D assemblies share the rod cell(s)
    seen = {c.id: c for r in un for u in r for c in _rod_cells(u) if c.id not in ids}
    assert seen and len(ids) == len(EJECT)
    core.universes = un
    for c in seen.values():
        c.translation = (0, 0, tip_bank - ZTIP0); c.name = 'rodD ' + c.name
    for c in ce:
        c.translation = (0, 0, (tip_eject if tip_eject is not None else tip_bank) - ZTIP0); c.name = 'rodE ' + c.name
    layer = split_fuel(m.geometry, nz)
    m.plots = openmc.Plots()
    s = m.settings
    s.temperature = {'default': T0, 'method': 'interpolation', 'range': (293.0, 2500.0), 'tolerance': 1000.0}
    s.source = openmc.IndependentSource(space=openmc.stats.Box((-161.3, -161.3, Z0), (161.3, 161.3, Z1)),
                                        constraints={'fissionable': True})
    s.output = {'tallies': False}
    m.tallies = openmc.Tallies()
    return m, layer


def region_mesh(nz=8):
    """15 x 15 assemblies x nz layers; contains all fuel, so its cells add up to the core."""
    h = NX * PITCH / 2
    me = openmc.RegularMesh(name='regions')
    me.dimension, me.lower_left, me.upper_right = (NX, NX, nz), (-h, -h, Z0), (h, h, Z1)
    return me
