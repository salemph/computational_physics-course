# Chapter 7 — Production Codes: Two Classic Problems in OpenMC, MCNP, Geant4 and SCALE

## 3.1 The two problems

Both problems use the same fifteen detectors: He-3 spheres of radius 2 cm filled to 4 atm at 293 K (atom density $`1.0014 \times 10^{- 4}`$ b$`^{- 1}`$cm$`^{- 1}`$), centred in the $`z = 0`$ plane at distances $`R = 25`$, 50, 100 cm from the origin and at angles $`\theta = 0{^\circ},45{^\circ},90{^\circ},135{^\circ},180{^\circ}`$ measured from the $`+ x`$ axis. The detector response is the He-3(n,p) reaction rate (MT 103), $`\int\Sigma_{n,p}(E)\phi(E)\, dV`$, per source neutron.

**Problem A — Cf-252 in a lead-shielded polyethylene block.** A point Cf-252 spontaneous-fission source at the origin, with the Watt spectrum $`f(E) \propto e^{- E/a}\sinh\sqrt{bE}`$, $`a = 1.025`$ MeV, $`b = 2.926`$ MeV$`^{- 1}`$ \[VERIFY: MCNP default Watt parameters for Cf-252 spontaneous fission; the Watt-fit evaluation of Cf-252 is Fröhner \[16\]\], sits inside a polyethylene cube (CH$`_{2}`$, 0.95 g cm$`^{- 3}`$, H bound in polyethylene: thermal scattering law $`S(\alpha,\beta)`$) of side 30 cm; a 5 cm lead slab (11.35 g cm$`^{- 3}`$) covers the $`+ x`$ face. The room is dry air out to 200 cm. Physics content: moderation in hydrogen, thermalisation, fast-neutron attenuation and scattering in lead, angular anisotropy of the leakage, $`1/R^{2}`$ geometric fall-off modified by air scattering.

**Problem B — Godiva.** A bare sphere of highly enriched uranium metal (ICSBEP HEU-MET-FAST-001 \[17\]): radius 8.7407 cm, atom densities U-234 $`4.9184 \times 10^{- 4}`$, U-235 $`4.4994 \times 10^{- 2}`$, U-238 $`2.4984 \times 10^{- 3}`$ b$`^{- 1}`$cm$`^{- 1}`$ \[VERIFY radius and densities against the current ICSBEP handbook; another evaluation quotes 8.7404 cm\], benchmark $`k_{eff} = 1.0000 \pm 0.0010`$ \[VERIFY\]. The detectors are in vacuum. Physics content: fast fission chain, $`k`$-eigenvalue, fission spectrum leakage. The one-group sphere Ua-1-0-SP of Chapters 1–2 is a “one-group Godiva”.

<figure>
<img src="docs/monte-carlo-deterministic-methods/media/media/rId195.png" style="width:5.54167in;height:1.81266in" alt="Geometry of the two problems in the z=0 plane (detectors drawn enlarged)." />
<figcaption><p>Geometry of the two problems in the <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>z</mi><mo>=</mo><mn>0</mn></mrow><annotation encoding="application/x-tex">z = 0</annotation></semantics></math> plane (detectors drawn enlarged).</p></figcaption>
</figure>

**Status of the inputs.** None of the four production codes could be run in the authoring environment (MCNP and SCALE are licence-controlled; Geant4 and OpenMC, with their nuclear data, were not installed). The inputs below are complete and annotated but **untested**; they are to be run by a licensed user, and Section 7.6 lists the results they must reproduce. Lines whose keyword syntax could not be checked against the current manual are marked \[VERIFY\].

## 3.2 OpenMC (Python API) \[14\]

OpenMC builds the model as Python objects and writes XML; the file `build_models.py` creates both problems.

| **Function / object** | **What it does** |
|:---|:---|
| `detector_cells(he3, outer)` | builds the 15 `openmc.Sphere` surfaces and `openmc.Cell`s; appends the outside half-space of each sphere to the list that defines the surrounding air / void cell, so that detectors are cut out of it |
| `he3_material()` | `openmc.Material` with nuclide `He3`, density in atom/b-cm |
| `problem_a()` | polyethylene (`add_element('H',2)`, `add_element('C',1)`, `add_s_alpha_beta('c_H_in_CH2')`), lead, air; the cube and slab as `RectangularParallelepiped` regions; `Settings(run_mode='fixed source')`; `IndependentSource` with `stats.Point`, `stats.Isotropic`, `stats.Watt(a=1.025e6, b=2.926e-6)` — **eV units** |
| `problem_b()` | HEU material with `set_density('sum')`; `Settings(run_mode='eigenvalue', particles=10000, batches=300, inactive=50)`; Shannon-entropy mesh over the core for source-convergence checks |
| `add_tallies()` | cell filter on detectors with scores `flux` and `(n,p)`; energy-binned spectra; a $`220 \times 220`$ mesh tally of the flux in the $`z = 0`$ plane |
| `report()` | reads the statepoint, prints flux, relative error and He-3(n,p) rate for each $`(R,\theta)`$, and $`k_{eff}`$ |

**Listing —** `prod/openmc/build_models.py`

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

## 3.3 MCNP6 \[18\]

An MCNP input consists of a title card, the cell cards, a blank line, the surface cards, a blank line and the data cards. Reading the Problem A input card by card:

- **Cell cards** `j m d geom imp:n=1`: cell number, material number, density (negative = g cm$`^{- 3}`$, positive = atoms b$`^{- 1}`$cm$`^{- 1}`$), geometry as a Boolean of signed surfaces (`-1` = inside surface 1), importance. Cell 30 (air) is *inside* the outer sphere 99 and *outside* everything else; cell 31 (importance 0) is the graveyard that kills escaping neutrons.
- **Surface cards**: `RPP xmin xmax ymin ymax zmin zmax` (box macrobody), `SPH x y z r`, `SO r` (sphere at the origin).
- `MODE N` — neutron transport only.
- `SDEF POS=0 0 0 ERG=D1` with `SP1 -3 1.025 2.926` — point source with the built-in Watt function (function −3, parameters $`a`$, $`b`$).
- `M1 1001.80c 2 6000.80c 1` and `MT1 poly.20t` — polyethylene and its $`S(\alpha,\beta)`$ table; **omitting the MT card is the most common error in moderated problems** (Section 7.7).
- `F4:N` **+** `FM4 (-1 3 103)` — cell-averaged flux in the 15 detectors multiplied by the atom density of the cell (`-1`) and by the cross section of material 3 for reaction 103 (n,p): reactions cm$`^{- 3}`$ per source neutron.
- `F14:N` **+** `E14` — energy-binned detector flux.
- `F25:N x y z R0` — point detectors at the 15 detector centres (next-event estimator), an independent estimate of the same flux.
- `NPS 1e8` — histories.

The Godiva input replaces the source by `KCODE 10000 1.0 50 300` (10 000 neutrons per cycle, initial guess 1.0, 50 inactive of 300 cycles) and `KSRC` (initial source points), and adds an `F1` surface current with energy bins for the leakage spectrum.

**Listing —** `prod/mcnp/cf252_shield.i`

    Cf-252 point source in a polyethylene block with a Pb shield; He-3 detectors
    c =====================================================================
    c  Problem A of Chapter 3 (lecture notes).  MCNP6.2 input.  UNTESTED here:
    c  to be run by a licensed user.  All tallies are per source neutron.
    c  Geometry: PE cube 30x30x30 cm centred at origin; Pb slab 5 cm on +x face
    c  15 He-3 detector spheres (r = 2 cm, 4 atm) at theta = 0,45,90,135,180 deg
    c  (theta measured from +x in the x-y plane) and R = 25, 50, 100 cm.
    c =====================================================================
    c ---------------- CELL CARDS -----------------------------------------
    c  cell mat  density      geometry                       importance
    1     1   -0.95        -1                         imp:n=1   $ polyethylene
    2     2   -11.35       -2                         imp:n=1   $ lead shield
    11    3    1.0014e-4  -11                         imp:n=1   $ det R=25  th=0
    12    3    1.0014e-4  -12                         imp:n=1   $ det R=25  th=45
    13    3    1.0014e-4  -13                         imp:n=1   $ det R=25  th=90
    14    3    1.0014e-4  -14                         imp:n=1   $ det R=25  th=135
    15    3    1.0014e-4  -15                         imp:n=1   $ det R=25  th=180
    16    3    1.0014e-4  -16                         imp:n=1   $ det R=50  th=0
    17    3    1.0014e-4  -17                         imp:n=1   $ det R=50  th=45
    18    3    1.0014e-4  -18                         imp:n=1   $ det R=50  th=90
    19    3    1.0014e-4  -19                         imp:n=1   $ det R=50  th=135
    20    3    1.0014e-4  -20                         imp:n=1   $ det R=50  th=180
    21    3    1.0014e-4  -21                         imp:n=1   $ det R=100 th=0
    22    3    1.0014e-4  -22                         imp:n=1   $ det R=100 th=45
    23    3    1.0014e-4  -23                         imp:n=1   $ det R=100 th=90
    24    3    1.0014e-4  -24                         imp:n=1   $ det R=100 th=135
    25    3    1.0014e-4  -25                         imp:n=1   $ det R=100 th=180
    30    4   -1.205e-3   -99 1 2 11 12 13 14 15 16 17 18 19 20 &
                           21 22 23 24 25              imp:n=1   $ room air
    31    0                99                          imp:n=0   $ graveyard

    c ---------------- SURFACE CARDS --------------------------------------
    1   RPP -15 15  -15 15  -15 15                    $ PE block
    2   RPP  15 20  -15 15  -15 15                    $ Pb slab on +x face
    11  SPH   25.0      0.0     0  2.0
    12  SPH   17.6777  17.6777  0  2.0
    13  SPH    0.0     25.0     0  2.0
    14  SPH  -17.6777  17.6777  0  2.0
    15  SPH  -25.0      0.0     0  2.0
    16  SPH   50.0      0.0     0  2.0
    17  SPH   35.3553  35.3553  0  2.0
    18  SPH    0.0     50.0     0  2.0
    19  SPH  -35.3553  35.3553  0  2.0
    20  SPH  -50.0      0.0     0  2.0
    21  SPH  100.0      0.0     0  2.0
    22  SPH   70.7107  70.7107  0  2.0
    23  SPH    0.0    100.0     0  2.0
    24  SPH  -70.7107  70.7107  0  2.0
    25  SPH -100.0      0.0     0  2.0
    99  SO  200                                        $ outer boundary

    c ---------------- DATA CARDS -----------------------------------------
    MODE N
    c --- source: Cf-252 spontaneous-fission Watt spectrum, a = 1.025 MeV, b = 2.926 /MeV
    SDEF  POS=0 0 0  ERG=D1  PAR=1
    SP1   -3  1.025  2.926
    c --- materials (ENDF/B-VII.1, 293.6 K libraries '.80c')
    M1    1001.80c  2   6000.80c  1                  $ polyethylene (CH2)n
    MT1   poly.20t                                   $ S(alpha,beta) H in CH2
    M2    82204.80c 0.014  82206.80c 0.241  82207.80c 0.221  82208.80c 0.524
    M3    2003.80c  1                                $ He-3 fill gas
    M4    7014.80c -0.7553  8016.80c -0.2318  18040.80c -0.0129   $ dry air
    c --- tallies
    F4:N  11 12 13 14 15 16 17 18 19 20 21 22 23 24 25   $ cell flux in detectors
    FM4   (-1 3 103)                                  $ x atom density x sigma(n,p): reactions/cm3
    F14:N 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25   $ plain cell flux
    E14   1e-9 1e-8 1e-7 1e-6 1e-5 1e-4 1e-3 1e-2 0.1 0.5 1 2 5 10 20
    F25:N  25 0 0 0   17.6777 17.6777 0 0   0 25 0 0   -17.6777 17.6777 0 0  &
           -25 0 0 0  50 0 0 0   35.3553 35.3553 0 0   0 50 0 0              &
           -35.3553 35.3553 0 0   -50 0 0 0   100 0 0 0  70.7107 70.7107 0 0 &
           0 100 0 0  -70.7107 70.7107 0 0  -100 0 0 0                       $ point detectors
    FC25  next-event point-detector flux at the 15 detector centres (no detector material)
    c --- run control
    NPS   1e8
    PRDMP 2j 1
    PRINT

**Listing —** `prod/mcnp/godiva.i`

    Godiva: bare HEU metal sphere (ICSBEP HEU-MET-FAST-001); leakage detectors
    c =====================================================================
    c  Problem B of Chapter 3.  MCNP6.2 input.  UNTESTED here (licensed code).
    c  Benchmark model: R = 8.7407 cm, atom densities from the ICSBEP evaluation
    c  [VERIFY radius and densities against the current ICSBEP handbook;
    c   IRDFF-II quotes R = 8.7404 cm].  Benchmark k_eff = 1.0000 +/- 0.0010.
    c  Detectors as in Problem A, but in vacuum.  Spherical symmetry => all five
    c  angles at one radius must agree within statistics (built-in verification).
    c  KCODE tallies are normalised per fission-source neutron.
    c =====================================================================
    1     1   4.798424e-2  -1                          imp:n=1   $ HEU sphere
    11    3   1.0014e-4   -11                          imp:n=1
    12    3   1.0014e-4   -12                          imp:n=1
    13    3   1.0014e-4   -13                          imp:n=1
    14    3   1.0014e-4   -14                          imp:n=1
    15    3   1.0014e-4   -15                          imp:n=1
    16    3   1.0014e-4   -16                          imp:n=1
    17    3   1.0014e-4   -17                          imp:n=1
    18    3   1.0014e-4   -18                          imp:n=1
    19    3   1.0014e-4   -19                          imp:n=1
    20    3   1.0014e-4   -20                          imp:n=1
    21    3   1.0014e-4   -21                          imp:n=1
    22    3   1.0014e-4   -22                          imp:n=1
    23    3   1.0014e-4   -23                          imp:n=1
    24    3   1.0014e-4   -24                          imp:n=1
    25    3   1.0014e-4   -25                          imp:n=1
    30    0              -99 1 11 12 13 14 15 16 17 18 19 20 &
                          21 22 23 24 25                imp:n=1   $ vacuum
    31    0               99                            imp:n=0

    1   SO   8.7407
    11  SPH   25.0      0.0     0  2.0
    12  SPH   17.6777  17.6777  0  2.0
    13  SPH    0.0     25.0     0  2.0
    14  SPH  -17.6777  17.6777  0  2.0
    15  SPH  -25.0      0.0     0  2.0
    16  SPH   50.0      0.0     0  2.0
    17  SPH   35.3553  35.3553  0  2.0
    18  SPH    0.0     50.0     0  2.0
    19  SPH  -35.3553  35.3553  0  2.0
    20  SPH  -50.0      0.0     0  2.0
    21  SPH  100.0      0.0     0  2.0
    22  SPH   70.7107  70.7107  0  2.0
    23  SPH    0.0    100.0     0  2.0
    24  SPH  -70.7107  70.7107  0  2.0
    25  SPH -100.0      0.0     0  2.0
    99  SO  200

    MODE N
    KCODE 10000 1.0 50 300                 $ histories/cycle, k guess, inactive, total cycles
    KSRC  0 0 0  3 0 0  -3 0 0  0 3 0  0 -3 0  0 0 3  0 0 -3
    M1    92234.80c 4.9184e-4  92235.80c 4.4994e-2  92238.80c 2.4984e-3
    M3    2003.80c  1
    F1:N  1                                 $ leakage current through the sphere surface
    E1    1e-3 0.01 0.1 0.5 1 2 3 5 10 20
    F4:N  11 12 13 14 15 16 17 18 19 20 21 22 23 24 25
    FM4   (-1 3 103)
    F14:N 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25
    F25:N  25 0 0 0   17.6777 17.6777 0 0   0 25 0 0   -17.6777 17.6777 0 0  &
           -25 0 0 0  50 0 0 0   35.3553 35.3553 0 0   0 50 0 0              &
           -35.3553 35.3553 0 0   -50 0 0 0   100 0 0 0  70.7107 70.7107 0 0 &
           0 100 0 0  -70.7107 70.7107 0 0  -100 0 0 0
    PRINT

## 3.4 Geant4 \[15\]

Geant4 is a C++ toolkit, not a program: the user writes the classes below and links them with the toolkit. It is a *fixed-source* code; it has no built-in $`k`$-eigenvalue iteration.

| **File / class** | **Role** | **Key calls** |
|:---|:---|:---|
| `nsrc.cc` — `main()` | creates the run manager, registers the user classes, executes a macro | `G4RunManagerFactory::CreateRunManager`, `QGSP_BIC_HP` (high-precision neutron data below 20 MeV), `G4ThermalNeutrons` (thermal scattering for `TS_` elements) \[VERIFY availability in your version\] |
| `DetectorConstruction::Construct()` | materials and geometry for Problem A or B (UI command `/nsrc/problem A|B`) | He-3 gas built from a `G4Isotope` at 4 atm; polyethylene with element `TS_H_of_Polyethylene`; `G4_Pb`; Godiva uranium from isotopic atom fractions, density from $`\sum N_{i}A_{i}/N_{A}`$; 15 `G4Orb` detectors placed with `G4PVPlacement` |
| `PrimaryGeneratorAction::GeneratePrimaries()` | one source neutron per event: isotropic direction; Watt energy by rejection (`SampleWatt`, verified in Section 1.1); Godiva: uniform position in the sphere | `G4ParticleGun` |
| `SteppingAction::UserSteppingAction()` | scoring: adds the step length inside detector $`i`$ to a **track-length estimator**; counts He-3 reactions; for Godiva counts neutrons produced by `nFission` | `G4Step::GetStepLength`, `GetProcessDefinedStep` |
| `RunAction::EndOfRunAction()` | converts sums to flux per source neutron, $`\phi_{i} = \sum\ell/\left( V_{i}N \right)`$, writes `nsrc_problemA.csv` | — |
| `runA.mac`, `runB.mac` | select the problem, initialise, seed, `beamOn` | `/nsrc/problem`, `/run/beamOn` |

For Godiva the Geant4 output “fission neutrons per source neutron” is the **first-generation multiplication** $`k_{1}`$ for a Watt-spectrum source spread uniformly in the sphere — *not* the fundamental-mode $`k_{eff}`$, because the source is not iterated to the fission eigen-distribution (Section 7.7). The full sources are in Appendix C; the scoring routine is:

    void SteppingAction::UserSteppingAction(const G4Step* step)
    {
      if (step->GetTrack()->GetDefinition() != G4Neutron::Definition()) return;
      auto* lv = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetLogicalVolume();
      for (int i = 0; i < 15; ++i)
        if (lv == fDet->detLV[i]) {
          fRun->AddTrackLength(i, step->GetStepLength());          // track-length estimator
          const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
          if (p && p->GetProcessName() == "neutronInelastic") fRun->AddReaction(i);  // He-3(n,p)
          break;
        }
      /* ... count nFission secondaries for Godiva ... */
    }

## 3.5 SCALE \[19\]

SCALE supplies **both** families of methods in one package, which makes it ideal for Chapter 8:

| **Input** | **Sequence** | **Method** |
|:---|:---|:---|
| `godiva_csas6.inp` | CSAS6 → KENO-VI | continuous-energy Monte Carlo $`k`$-eigenvalue (`ce_v7.1`); `gen=350 npg=10000 nsk=50` |
| `godiva_csas1_xsdrn.inp` | CSAS1 → XSDRNPM | **deterministic** 1-D spherical $`S_{16}`$, 252 groups — the same sphere solved with discrete ordinates |
| `cf252_mavric.inp` | MAVRIC = Denovo + CADIS + Monaco | **hybrid**: a 3-D $`S_{N}`$ adjoint (Denovo) for the hardest detector builds weight windows and a biased source (CADIS \[13\]); Monaco then runs multigroup Monte Carlo |

Composition lines read `nuclide mixture 0 atom-density temperature end` (or `name mixture den=ρ 1.0 T end`). KENO-VI geometry uses `sphere`, `cuboid`, `media mixture bias regions` and `boundary`. In MAVRIC the `definitions` block holds detector `location`s, the He-3 (n,p) `response`, the Watt `distribution` and the Denovo `gridGeometry`; `importanceMap` points the adjoint source at detector 11 ($`R = 100`$ cm, $`\theta = 0{^\circ}`$, behind the lead), the deepest-penetration tally.

**Listing —** `prod/scale/godiva_csas6.inp`

    =csas6
    Godiva bare HEU sphere (ICSBEP HEU-MET-FAST-001), KENO-VI continuous energy
    ' -----------------------------------------------------------------------------
    '  Problem B, Chapter 3.  SCALE 6.2/6.3 CSAS6 sequence.  UNTESTED here.
    '  composition entry:  nuclide  mixture  0  atom-density(b^-1 cm^-1)  T(K)  end
    '  gen = total generations, npg = neutrons per generation, nsk = skipped gens
    ' -----------------------------------------------------------------------------
    ce_v7.1
    read composition
      u-234  1  0  4.9184-4  293  end
      u-235  1  0  4.4994-2  293  end
      u-238  1  0  2.4984-3  293  end
    end composition
    read parameter
      gen=350  npg=10000  nsk=50  htm=no
      fdn=yes                        ' print fission densities (source-shape check)
    end parameter
    read geometry
    global unit 1
      sphere 1 8.7407                ' R = 8.7407 cm  [VERIFY vs ICSBEP; IRDFF-II: 8.7404]
      media 1 1 1                    ' mixture 1, bias id 1, region inside sphere 1
      boundary 1
    end geometry
    end data
    end

The MAVRIC and XSDRNPM inputs are listed in Appendix C.

## 3.6 What the runs must reproduce — a verification checklist

Before believing any detector number, the licensed user should check:

1.  **Godiva** $`k_{eff}`$ within about $`2\sigma`$ of $`1.0000 \pm 0.0010`$ (benchmark uncertainty \[17\]) for MCNP, OpenMC and KENO-VI with ENDF/B-VII.1 data, and the XSDRNPM $`S_{16}`$ value within the group-structure error of the Monte Carlo values; monitor the Shannon entropy (OpenMC `entropy_mesh`, MCNP `HSRC`) for a plateau before the first active cycle.
2.  **Spherical symmetry (Problem B).** At each $`R`$ the five angular detectors must agree within statistics — a free test of geometry, source sampling and tallies.
3.  **Inverse-square law (Problem B).** In vacuum the detector flux is $`\phi(R) \approx P_{L}/\left( 4\pi R^{2} \right)`$ per fission neutron, with $`P_{L}`$ the leakage probability. In the one-group model, criticality requires $`1 - P_{L} = \Sigma_{a}/\left( \nu\Sigma_{f} \right)`$, i.e. $`P_{L} = 0.556`$, giving $`\phi \approx 7.1 \times 10^{- 5}`$, $`1.8 \times 10^{- 5}`$ and $`4.4 \times 10^{- 6}`$ cm$`^{- 2}`$ per fission neutron at 25, 50 and 100 cm; the real Godiva should be of the same order, and the ratios between radii must be 4 and 16 to within the finite-detector correction.
4.  **Cell versus point detector (both problems).** F4 and F5 (MCNP), or cell flux and the analytic $`1/R^{2}`$ value, must agree within statistics.
5.  **Problem A anisotropy.** The fast flux at $`\theta = 0{^\circ}`$ (through lead) differs from $`180{^\circ}`$ (through 15 cm of bare polyethylene); the 45° and 135° detectors see the block corners, i.e. longer hydrogen paths ($`15\sqrt{2}`$ cm) and a softer spectrum. Thermal-group flux must be sensitive to the $`S(\alpha,\beta)`$ table — run once without it to see how large the error is.
6.  **Code-to-code agreement.** MCNP, OpenMC, Geant4 and MAVRIC for Problem A should agree within combined statistics plus the spread expected from different data libraries and thermal-scattering treatments (typically a few per cent for the thermal He-3 response); the FOM of MAVRIC for detector 11 should be orders of magnitude above analog MCNP.

A blank result table (to be filled by the licensed user) is provided in Exercise 7.1.

## 3.7 Pitfalls specific to production codes

- **Units.** OpenMC uses eV for the Watt parameters ($`a = 1.025 \times 10^{6}`$ eV, $`b = 2.926 \times 10^{- 6}`$ eV$`^{- 1}`$), MCNP and SCALE use MeV; a unit error moves the source spectrum by a factor of $`10^{6}`$ and the code still runs.
- **Density sign in MCNP** (negative = g cm$`^{- 3}`$, positive = atoms b$`^{- 1}`$cm$`^{- 1}`$).
- **Missing thermal scattering laws** (`MT poly.20t`, `c_H_in_CH2`, `TS_H_of_Polyethylene`): free-gas hydrogen over-predicts thermal up-scattering and distorts the He-3 response.
- **Library mixing** (e.g. ENDF/B-VII.1 `.80c` with VIII.0 $`S(\alpha,\beta)`$ tables) — keep one evaluation throughout.
- **Point detectors near scatterers** have unbounded variance — use an exclusion radius $`R_{0}`$ or cell tallies.
- **Geant4 is not a criticality code**: the “$`k`$” from one generation depends on the assumed starting source; use MCNP/OpenMC/KENO for $`k_{eff}`$.
- **Detectors perturb each other.** 15 He-3 spheres are thin absorbers, but a real He-3 tube with polyethylene moderator would not be: each geometry must model the actual detector.
- **The deep-penetration detector** ($`R = 100`$ cm behind lead) has the lowest FOM: in analog MCNP/OpenMC it may need weight windows; MAVRIC/CADIS addresses this automatically (Chapter 8).

## 3.8 Exercises (solutions in Appendix A)

**7.1** Fill the table $`\{ R,\theta\} \times \{\text{MCNP F4, MCNP F25, OpenMC, Geant4, MAVRIC}\}`$ for Problem A, with relative errors, and identify every pair of entries that disagrees by more than $`3\sigma`$. Propose a reason for each.

**7.2** Convert the per-source-neutron He-3 reaction rate to counts per second for a 10 µg Cf-252 source, and estimate the counting time for 1% statistics at $`R = 100`$ cm, $`\theta = 0{^\circ}`$.

**7.3** Explain why the five angular detectors at one radius must agree in Problem B but not in Problem A, and what result in Problem B would indicate a geometry error.

**7.4** Starting Geant4 Godiva with a uniform Watt source gives a first-generation multiplication $`k_{1}`$. Explain, using Eq. (1.5), why $`k_{1} \neq k_{eff}`$ and how one would iterate Geant4 generation by generation to obtain $`k_{eff}`$.

**7.5** Rewrite the OpenMC source for an AmBe $`(\alpha,n)`$ source using a tabulated spectrum (`openmc.stats.Tabular`) and identify every other change needed.

## References for Chapter 7

\[13\] Wagner & Haghighat (1998). \[14\] Romano et al. (2015). \[15\] Agostinelli et al. (2003). \[16\] Fröhner (1990). \[17\] ICSBEP Handbook, HEU-MET-FAST-001. \[18\] MCNP6.2 documentation. \[19\] SCALE code system manual.
