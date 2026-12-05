# Chapter 3 — Production Codes: Two Classic Problems in OpenMC, MCNP, Geant4 and SCALE

## 3.1 The two problems

Both problems use the same fifteen detectors: He-3 spheres of radius 2 cm filled to 4 atm at 293 K (atom density $1.0014\times10^{-4}$ b$^{-1}$cm$^{-1}$), centred in the $z=0$ plane at distances $R=25$, 50, 100 cm from the origin and at angles $\theta=0°,45°,90°,135°,180°$ measured from the $+x$ axis. The detector response is the He-3(n,p) reaction rate (MT 103), $\int\Sigma_{n,p}(E)\phi(E)\,dV$, per source neutron.

**Problem A — Cf-252 in a lead-shielded polyethylene block.** A point Cf-252 spontaneous-fission source at the origin, with the Watt spectrum $f(E)\propto e^{-E/a}\sinh\sqrt{bE}$, $a=1.025$ MeV, $b=2.926$ MeV$^{-1}$ [VERIFY: MCNP default Watt parameters for Cf-252 spontaneous fission; the Watt-fit evaluation of Cf-252 is Fröhner [16]], sits inside a polyethylene cube (CH$_2$, 0.95 g cm$^{-3}$, H bound in polyethylene: thermal scattering law $S(\alpha,\beta)$) of side 30 cm; a 5 cm lead slab (11.35 g cm$^{-3}$) covers the $+x$ face. The room is dry air out to 200 cm. Physics content: moderation in hydrogen, thermalisation, fast-neutron attenuation and scattering in lead, angular anisotropy of the leakage, $1/R^2$ geometric fall-off modified by air scattering.

**Problem B — Godiva.** A bare sphere of highly enriched uranium metal (ICSBEP HEU-MET-FAST-001 [17]): radius 8.7407 cm, atom densities U-234 $4.9184\times10^{-4}$, U-235 $4.4994\times10^{-2}$, U-238 $2.4984\times10^{-3}$ b$^{-1}$cm$^{-1}$ [VERIFY radius and densities against the current ICSBEP handbook; another evaluation quotes 8.7404 cm], benchmark $k_{\mathrm{eff}}=1.0000\pm0.0010$ [VERIFY]. The detectors are in vacuum. Physics content: fast fission chain, $k$-eigenvalue, fission spectrum leakage. The one-group sphere Ua-1-0-SP of Chapters 1–2 is a "one-group Godiva".

![Geometry of the two problems in the $z=0$ plane (detectors drawn enlarged).](/home/claude/lec/figs/prod_geometry.png){width=95%}

**Status of the inputs.** None of the four production codes could be run in the authoring environment (MCNP and SCALE are licence-controlled; Geant4 and OpenMC, with their nuclear data, were not installed). The inputs below are complete and annotated but **untested**; they are to be run by a licensed user, and Section 3.6 lists the results they must reproduce. Lines whose keyword syntax could not be checked against the current manual are marked [VERIFY].

## 3.2 OpenMC (Python API) [14]

OpenMC builds the model as Python objects and writes XML; the file `build_models.py` creates both problems.

| Function / object | What it does |
|---|---|
| `detector_cells(he3, outer)` | builds the 15 `openmc.Sphere` surfaces and `openmc.Cell`s; appends the outside half-space of each sphere to the list that defines the surrounding air / void cell, so that detectors are cut out of it |
| `he3_material()` | `openmc.Material` with nuclide `He3`, density in atom/b-cm |
| `problem_a()` | polyethylene (`add_element('H',2)`, `add_element('C',1)`, `add_s_alpha_beta('c_H_in_CH2')`), lead, air; the cube and slab as `RectangularParallelepiped` regions; `Settings(run_mode='fixed source')`; `IndependentSource` with `stats.Point`, `stats.Isotropic`, `stats.Watt(a=1.025e6, b=2.926e-6)` — **eV units** |
| `problem_b()` | HEU material with `set_density('sum')`; `Settings(run_mode='eigenvalue', particles=10000, batches=300, inactive=50)`; Shannon-entropy mesh over the core for source-convergence checks |
| `add_tallies()` | cell filter on detectors with scores `flux` and `(n,p)`; energy-binned spectra; a $220\times220$ mesh tally of the flux in the $z=0$ plane |
| `report()` | reads the statepoint, prints flux, relative error and He-3(n,p) rate for each $(R,\theta)$, and $k_{\mathrm{eff}}$ |

@@INCLUDE /home/claude/lec/code/prod/openmc/build_models.py python@@

## 3.3 MCNP6 [18]

An MCNP input consists of a title card, the cell cards, a blank line, the surface cards, a blank line and the data cards. Reading the Problem A input card by card:

* **Cell cards** `j m d geom imp:n=1`: cell number, material number, density (negative = g cm$^{-3}$, positive = atoms b$^{-1}$cm$^{-1}$), geometry as a Boolean of signed surfaces (`-1` = inside surface 1), importance. Cell 30 (air) is *inside* the outer sphere 99 and *outside* everything else; cell 31 (importance 0) is the graveyard that kills escaping neutrons.
* **Surface cards**: `RPP xmin xmax ymin ymax zmin zmax` (box macrobody), `SPH x y z r`, `SO r` (sphere at the origin).
* **`MODE N`** — neutron transport only.
* **`SDEF POS=0 0 0 ERG=D1`** with **`SP1 -3 1.025 2.926`** — point source with the built-in Watt function (function −3, parameters $a$, $b$).
* **`M1 1001.80c 2 6000.80c 1`** and **`MT1 poly.20t`** — polyethylene and its $S(\alpha,\beta)$ table; **omitting the MT card is the most common error in moderated problems** (Section 3.7).
* **`F4:N` + `FM4 (-1 3 103)`** — cell-averaged flux in the 15 detectors multiplied by the atom density of the cell (`-1`) and by the cross section of material 3 for reaction 103 (n,p): reactions cm$^{-3}$ per source neutron.
* **`F14:N` + `E14`** — energy-binned detector flux.
* **`F25:N x y z R0`** — point detectors at the 15 detector centres (next-event estimator), an independent estimate of the same flux.
* **`NPS 1e8`** — histories.

The Godiva input replaces the source by **`KCODE 10000 1.0 50 300`** (10 000 neutrons per cycle, initial guess 1.0, 50 inactive of 300 cycles) and **`KSRC`** (initial source points), and adds an `F1` surface current with energy bins for the leakage spectrum.

@@INCLUDE /home/claude/lec/code/prod/mcnp/cf252_shield.i text@@

@@INCLUDE /home/claude/lec/code/prod/mcnp/godiva.i text@@

## 3.4 Geant4 [15]

Geant4 is a C++ toolkit, not a program: the user writes the classes below and links them with the toolkit. It is a *fixed-source* code; it has no built-in $k$-eigenvalue iteration.

| File / class | Role | Key calls |
|---|---|---|
| `nsrc.cc` — `main()` | creates the run manager, registers the user classes, executes a macro | `G4RunManagerFactory::CreateRunManager`, `QGSP_BIC_HP` (high-precision neutron data below 20 MeV), `G4ThermalNeutrons` (thermal scattering for `TS_` elements) [VERIFY availability in your version] |
| `DetectorConstruction::Construct()` | materials and geometry for Problem A or B (UI command `/nsrc/problem A|B`) | He-3 gas built from a `G4Isotope` at 4 atm; polyethylene with element `TS_H_of_Polyethylene`; `G4_Pb`; Godiva uranium from isotopic atom fractions, density from $\sum N_iA_i/N_A$; 15 `G4Orb` detectors placed with `G4PVPlacement` |
| `PrimaryGeneratorAction::GeneratePrimaries()` | one source neutron per event: isotropic direction; Watt energy by rejection (`SampleWatt`, verified in Section 1.1); Godiva: uniform position in the sphere | `G4ParticleGun` |
| `SteppingAction::UserSteppingAction()` | scoring: adds the step length inside detector $i$ to a **track-length estimator**; counts He-3 reactions; for Godiva counts neutrons produced by `nFission` | `G4Step::GetStepLength`, `GetProcessDefinedStep` |
| `RunAction::EndOfRunAction()` | converts sums to flux per source neutron, $\phi_i=\sum\ell/(V_iN)$, writes `nsrc_problemA.csv` | — |
| `runA.mac`, `runB.mac` | select the problem, initialise, seed, `beamOn` | `/nsrc/problem`, `/run/beamOn` |

For Godiva the Geant4 output "fission neutrons per source neutron" is the **first-generation multiplication** $k_1$ for a Watt-spectrum source spread uniformly in the sphere — *not* the fundamental-mode $k_{\mathrm{eff}}$, because the source is not iterated to the fission eigen-distribution (Section 3.7). The full sources are in Appendix C; the scoring routine is:

```cpp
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
```

## 3.5 SCALE [19]

SCALE supplies **both** families of methods in one package, which makes it ideal for Chapter 4:

| Input | Sequence | Method |
|---|---|---|
| `godiva_csas6.inp` | CSAS6 → KENO-VI | continuous-energy Monte Carlo $k$-eigenvalue (`ce_v7.1`); `gen=350 npg=10000 nsk=50` |
| `godiva_csas1_xsdrn.inp` | CSAS1 → XSDRNPM | **deterministic** 1-D spherical $S_{16}$, 252 groups — the same sphere solved with discrete ordinates |
| `cf252_mavric.inp` | MAVRIC = Denovo + CADIS + Monaco | **hybrid**: a 3-D $S_N$ adjoint (Denovo) for the hardest detector builds weight windows and a biased source (CADIS [13]); Monaco then runs multigroup Monte Carlo |

Composition lines read `nuclide mixture 0 atom-density temperature end` (or `name mixture den=ρ 1.0 T end`). KENO-VI geometry uses `sphere`, `cuboid`, `media mixture bias regions` and `boundary`. In MAVRIC the `definitions` block holds detector `location`s, the He-3 (n,p) `response`, the Watt `distribution` and the Denovo `gridGeometry`; `importanceMap` points the adjoint source at detector 11 ($R=100$ cm, $\theta=0°$, behind the lead), the deepest-penetration tally.

@@INCLUDE /home/claude/lec/code/prod/scale/godiva_csas6.inp text@@

The MAVRIC and XSDRNPM inputs are listed in Appendix C.

## 3.6 What the runs must reproduce — a verification checklist

Before believing any detector number, the licensed user should check:

1. **Godiva $k_{\mathrm{eff}}$** within about $2\sigma$ of $1.0000\pm0.0010$ (benchmark uncertainty [17]) for MCNP, OpenMC and KENO-VI with ENDF/B-VII.1 data, and the XSDRNPM $S_{16}$ value within the group-structure error of the Monte Carlo values; monitor the Shannon entropy (OpenMC `entropy_mesh`, MCNP `HSRC`) for a plateau before the first active cycle.
2. **Spherical symmetry (Problem B).** At each $R$ the five angular detectors must agree within statistics — a free test of geometry, source sampling and tallies.
3. **Inverse-square law (Problem B).** In vacuum the detector flux is $\phi(R)\approx P_L/(4\pi R^2)$ per fission neutron, with $P_L$ the leakage probability. In the one-group model, criticality requires $1-P_L=\Sigma_a/(\nu\Sigma_f)$, i.e. $P_L=0.556$, giving $\phi\approx7.1\times10^{-5}$, $1.8\times10^{-5}$ and $4.4\times10^{-6}$ cm$^{-2}$ per fission neutron at 25, 50 and 100 cm; the real Godiva should be of the same order, and the ratios between radii must be 4 and 16 to within the finite-detector correction.
4. **Cell versus point detector (both problems).** F4 and F5 (MCNP), or cell flux and the analytic $1/R^2$ value, must agree within statistics.
5. **Problem A anisotropy.** The fast flux at $\theta=0°$ (through lead) differs from $180°$ (through 15 cm of bare polyethylene); the 45° and 135° detectors see the block corners, i.e. longer hydrogen paths ($15\sqrt2$ cm) and a softer spectrum. Thermal-group flux must be sensitive to the $S(\alpha,\beta)$ table — run once without it to see how large the error is.
6. **Code-to-code agreement.** MCNP, OpenMC, Geant4 and MAVRIC for Problem A should agree within combined statistics plus the spread expected from different data libraries and thermal-scattering treatments (typically a few per cent for the thermal He-3 response); the FOM of MAVRIC for detector 11 should be orders of magnitude above analog MCNP.

A blank result table (to be filled by the licensed user) is provided in Exercise 3.1.

## 3.7 Pitfalls specific to production codes

* **Units.** OpenMC uses eV for the Watt parameters ($a=1.025\times10^6$ eV, $b=2.926\times10^{-6}$ eV$^{-1}$), MCNP and SCALE use MeV; a unit error moves the source spectrum by a factor of $10^6$ and the code still runs.
* **Density sign in MCNP** (negative = g cm$^{-3}$, positive = atoms b$^{-1}$cm$^{-1}$).
* **Missing thermal scattering laws** (`MT poly.20t`, `c_H_in_CH2`, `TS_H_of_Polyethylene`): free-gas hydrogen over-predicts thermal up-scattering and distorts the He-3 response.
* **Library mixing** (e.g. ENDF/B-VII.1 `.80c` with VIII.0 $S(\alpha,\beta)$ tables) — keep one evaluation throughout.
* **Point detectors near scatterers** have unbounded variance — use an exclusion radius $R_0$ or cell tallies.
* **Geant4 is not a criticality code**: the "$k$" from one generation depends on the assumed starting source; use MCNP/OpenMC/KENO for $k_{\mathrm{eff}}$.
* **Detectors perturb each other.** 15 He-3 spheres are thin absorbers, but a real He-3 tube with polyethylene moderator would not be: each geometry must model the actual detector.
* **The deep-penetration detector** ($R=100$ cm behind lead) has the lowest FOM: in analog MCNP/OpenMC it may need weight windows; MAVRIC/CADIS addresses this automatically (Chapter 4).

## 3.8 Exercises (solutions in Appendix A)

**3.1** Fill the table $\{R,\theta\}\times\{\text{MCNP F4, MCNP F25, OpenMC, Geant4, MAVRIC}\}$ for Problem A, with relative errors, and identify every pair of entries that disagrees by more than $3\sigma$. Propose a reason for each.

**3.2** Convert the per-source-neutron He-3 reaction rate to counts per second for a 10 µg Cf-252 source, and estimate the counting time for 1% statistics at $R=100$ cm, $\theta=0°$.

**3.3** Explain why the five angular detectors at one radius must agree in Problem B but not in Problem A, and what result in Problem B would indicate a geometry error.

**3.4** Starting Geant4 Godiva with a uniform Watt source gives a first-generation multiplication $k_1$. Explain, using Eq. (1.5), why $k_1\ne k_{\mathrm{eff}}$ and how one would iterate Geant4 generation by generation to obtain $k_{\mathrm{eff}}$.

**3.5** Rewrite the OpenMC source for an AmBe $(\alpha,n)$ source using a tabulated spectrum (`openmc.stats.Tabular`) and identify every other change needed.

## References for Chapter 3 {-}

[13] Wagner & Haghighat (1998). [14] Romano et al. (2015). [15] Agostinelli et al. (2003). [16] Fröhner (1990). [17] ICSBEP Handbook, HEU-MET-FAST-001. [18] MCNP6.2 documentation. [19] SCALE code system manual.

\newpage
