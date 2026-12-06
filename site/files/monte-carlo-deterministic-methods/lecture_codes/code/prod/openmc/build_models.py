#!/usr/bin/env python3
"""build_models.py -- OpenMC models for Problem A (Cf-252 + PE + Pb) and Problem B (Godiva).

UNTESTED here (OpenMC + ENDF/B-VII.1 or VIII.0 HDF5 data were not available in the
authoring environment).  Requires OpenMC >= 0.13 and OPENMC_CROSS_SECTIONS set.

usage:  python3 build_models.py cf252   ->  writes model XML, then:  openmc
        python3 build_models.py godiva
        python3 build_models.py cf252 --run   (runs and prints the detector table)
"""
import math
import sys
import openmc

ANGLES = (0, 45, 90, 135, 180)          # degrees from +x, in the x-y plane
RADII = (25.0, 50.0, 100.0)             # cm
R_DET = 2.0                             # detector sphere radius, cm
HE3_DENS = 1.0014e-4                    # atoms/b-cm  (4 atm at 293 K)


def detector_cells(he3, outer_regions):
    """Create 15 He-3 detector spheres; return (cells, list of (R, theta, cell))."""
    cells, info = [], []
    for R in RADII:
        for th in ANGLES:
            x, y = R * math.cos(math.radians(th)), R * math.sin(math.radians(th))
            s = openmc.Sphere(x0=x, y0=y, z0=0.0, r=R_DET)
            c = openmc.Cell(name=f'det_R{R:g}_th{th}', fill=he3, region=-s)
            cells.append(c)
            info.append((R, th, c))
            outer_regions.append(+s)
    return cells, info


def he3_material():
    m = openmc.Material(name='He-3 fill gas 4 atm')
    m.add_nuclide('He3', 1.0)
    m.set_density('atom/b-cm', HE3_DENS)
    return m


def problem_a():
    pe = openmc.Material(name='polyethylene')
    pe.add_element('H', 2.0); pe.add_element('C', 1.0)
    pe.set_density('g/cm3', 0.95)
    pe.add_s_alpha_beta('c_H_in_CH2')                 # thermal scattering law
    pb = openmc.Material(name='lead')
    pb.add_element('Pb', 1.0); pb.set_density('g/cm3', 11.35)
    air = openmc.Material(name='dry air')
    air.add_element('N', 0.7553, 'wo'); air.add_element('O', 0.2318, 'wo')
    air.add_element('Ar', 0.0129, 'wo'); air.set_density('g/cm3', 1.205e-3)
    he3 = he3_material()

    block = openmc.model.RectangularParallelepiped(-15, 15, -15, 15, -15, 15)
    shield = openmc.model.RectangularParallelepiped(15, 20, -15, 15, -15, 15)
    world = openmc.Sphere(r=200.0, boundary_type='vacuum')
    c_pe = openmc.Cell(name='PE block', fill=pe, region=-block)
    c_pb = openmc.Cell(name='Pb shield', fill=pb, region=-shield)
    air_region = [-world, +block, +shield]
    dets, info = detector_cells(he3, air_region)
    c_air = openmc.Cell(name='room air', fill=air, region=openmc.Intersection(air_region))
    geom = openmc.Geometry([c_pe, c_pb, c_air] + dets)

    st = openmc.Settings()
    st.run_mode = 'fixed source'
    st.particles = 1_000_000
    st.batches = 100
    src = openmc.IndependentSource()                  # openmc.Source in OpenMC < 0.14
    src.space = openmc.stats.Point((0.0, 0.0, 0.0))
    src.angle = openmc.stats.Isotropic()
    src.energy = openmc.stats.Watt(a=1.025e6, b=2.926e-6)   # eV and 1/eV
    st.source = src
    return openmc.Model(geom, openmc.Materials([pe, pb, air, he3]), st), info


def problem_b():
    heu = openmc.Material(name='Godiva HEU')
    heu.add_nuclide('U234', 4.9184e-4); heu.add_nuclide('U235', 4.4994e-2)
    heu.add_nuclide('U238', 2.4984e-3)
    heu.set_density('sum')                             # density = sum of atom densities
    he3 = he3_material()
    core = openmc.Sphere(r=8.7407)
    world = openmc.Sphere(r=200.0, boundary_type='vacuum')
    c_core = openmc.Cell(name='HEU sphere', fill=heu, region=-core)
    void_region = [-world, +core]
    dets, info = detector_cells(he3, void_region)
    c_void = openmc.Cell(name='vacuum', region=openmc.Intersection(void_region))
    geom = openmc.Geometry([c_core, c_void] + dets)
    st = openmc.Settings()
    st.run_mode = 'eigenvalue'
    st.particles, st.batches, st.inactive = 10000, 300, 50
    st.source = openmc.IndependentSource(space=openmc.stats.Point((0, 0, 0)))
    st.entropy_mesh = openmc.RegularMesh.from_domain(c_core, dimension=(8, 8, 8))  # source diagnostics
    return openmc.Model(geom, openmc.Materials([heu, he3]), st), info


def add_tallies(model, info, leak_surface=None):
    tl = openmc.Tallies()
    t = openmc.Tally(name='detectors')
    t.filters = [openmc.CellFilter([c for _, _, c in info])]
    t.scores = ['flux', '(n,p)']                       # (n,p) on He-3 = detector response
    tl.append(t)
    ts = openmc.Tally(name='detector spectra')
    ts.filters = [openmc.CellFilter([c for _, _, c in info]),
                  openmc.EnergyFilter([1e-5, 1e-2, 1e-1, 1, 10, 1e2, 1e3, 1e4, 1e5, 5e5, 1e6, 2e6, 5e6, 2e7])]
    ts.scores = ['flux']
    tl.append(ts)
    mesh = openmc.RegularMesh()
    mesh.lower_left, mesh.upper_right, mesh.dimension = (-110, -110, -1), (110, 110, 1), (220, 220, 1)
    tm = openmc.Tally(name='flux map z=0')
    tm.filters = [openmc.MeshFilter(mesh)]
    tm.scores = ['flux']
    tl.append(tm)
    model.tallies = tl


def report(sp_file, info):
    sp = openmc.StatePoint(sp_file)
    t = sp.get_tally(name='detectors')
    flux = t.get_values(scores=['flux']).ravel()
    fsd = t.get_values(scores=['flux'], value='std_dev').ravel()
    rr = t.get_values(scores=['(n,p)']).ravel()
    print(' R[cm] theta  flux/src (cm^-2 per cm^3 vol.)   rel.err   He3(n,p)/src')
    for (R, th, _), f, s, r in zip(info, flux, fsd, rr):
        print(f'{R:6.0f} {th:5d}  {f:14.5e}  {s / f if f else 0:8.4f}  {r:12.5e}')
    if sp.run_mode == 'eigenvalue':
        print('k_eff =', sp.keff)


if __name__ == '__main__':
    which = sys.argv[1]
    model, info = problem_a() if which == 'cf252' else problem_b()
    add_tallies(model, info)
    model.export_to_model_xml() if hasattr(model, 'export_to_model_xml') else model.export_to_xml()
    if '--run' in sys.argv:
        sp = model.run()
        report(sp, info)
