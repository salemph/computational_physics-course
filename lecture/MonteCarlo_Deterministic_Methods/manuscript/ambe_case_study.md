---
title: "Case Study — Am–Be Source, Lead Capsule and Detectors: SCALE and Geant4"
---

# Overview

This case study reviews and corrects two production-code projects and puts them side by side:

-   a **SCALE** input (`detector.inp`) that chains **CSAS6/KENO-VI → MT2MSM → MAVRIC**: a $k$-eigenvalue calculation of the Jezebel plutonium sphere collects the fission source on a mesh, MT2MSM converts it into a mesh source, and MAVRIC transports that source to a small sphere of air 100 cm away;
-   a **Geant4** application of an **Am–Be neutron source in a lead capsule** seen by three He-3 and three NaI(Tl)-equivalent detectors, with a staged *source → phase space → detector* workflow that borrows the architecture of the SCALE chain.

Both follow the plan of the production-code chapter of the lecture notes (Chapter 7): what the code computes, how the input is built, what was wrong, how it was fixed, and how the result must be checked before it is believed.

```{admonition} Status of the codes
:class: note
The SCALE input was checked card by card; it is consistent and needed no syntax change (comments were added; one modelling substitution — gallium entered as copper — is flagged). The Geant4 sources were **compiled** (syntax and type check, `g++ -std=c++17 -Wall -Wextra`) against the Geant4 11.3.2 headers with zero errors and zero warnings — the original phase-space writer did **not** compile. Neither code could be **run** here: SCALE is licence-controlled and the Geant4 neutron data (G4NDL) were not available. The Python scripts were run on synthetic output files, and the independent check in "Why the He-3 volumes recorded zero energy" runs in your browser.
```

## The staged workflow in SCALE and in Geant4

The SCALE chain separates *where the neutrons come from* from *how they reach the detector*. Geant4 has no criticality solver, so the analogue is architectural, not literal:

| SCALE stage | role | Geant4 analogue in this project |
|---|---|---|
| CSAS6 / KENO-VI | $k$-eigenvalue calculation; fission source collected on `read grid 1` (`cds=yes`) | **Stage A** (`--mode stageA`): Am–Be source and lead capsule only; every particle leaving the outer capsule surface is recorded and killed |
| MT2MSM | converts the KENO fission-source map into a mesh source file (`.msm`) | **phase-space file**: particle, energy, position, direction, time, weight, event and track IDs, creator process; side-car `.meta.json` with the number of source histories |
| MAVRIC / Monaco | fixed-source transport with `noFissions`, region tally in the air sphere | **Stage B** (`--mode stageB`): detectors only; the phase space is replayed, one Geant4 event per Stage A source event |

The hand-off is exact only if the file keeps **everything** the downstream transport needs: an energy histogram alone would lose the position–direction correlation of the leaking particles, and replaying one record per event would break the correlation between particles that left the capsule together. The normalisation is per *source* history of the first stage (KENO: per fission neutron; Stage A: per Am–Be neutron), never per record of the second stage.

**When not to stage.** For a compact problem in which source and detectors sit in one geometry, a single run (`--mode full`) is simpler and has no hand-off error. Staging pays when the source stage is expensive or one source is reused for many detector or shielding configurations — and it neglects particles that leave the capsule, scatter in the detectors and come back into the capsule (here a negligible effect: the detectors subtend about $10^{- 3}$ of the solid angle each).

## Summary of the review

| item | finding | action |
|---|---|---|
| SCALE `detector.inp` | consistent: volumes, boundary, grid, start data, region numbering, `noFissions` checked; gallium of the benchmark entered as `cu` | comments added; Ga substitution flagged; no syntax change |
| SCALE `read biasing` | `windowRatio` alone has no effect without an importance map (analog run); analog is adequate here | documented |
| Geant4 spectrum reader | the file starts with four `#` lines and a header; the reader discarded one line and called `std::stod("energy_MeV")` → the program stopped before the first event | robust reader: comments, blanks and text lines skipped; energies must increase |
| Geant4 spectrum sampling | 43 discrete energies (delta functions) | histogram sampling inside each bin |
| He-3 density | 0.000537 g/cm³ is 4 atm at **0 °C**; the material was declared at 20 °C | ideal-gas density 0.000502 g/cm³ at 293.15 K |
| **He-3: 306 entries, 0 MeV** | not a scoring bug: bare He-3 is almost transparent to fast neutrons (≤ 0.17 expected interactions) | proven in "Why the He-3 volumes recorded zero energy"; `he3test` mode (thermal beam) added |
| scoring | entries, unique particles and energy deposit were mixed | separate tallies: entries, unique tracks, He-3(n,p)T captures, $E_{dep}$ split by heavy charged / e± / other |
| `PhaseSpaceWriter` | did not compile (`G4VProcess` incomplete); `event_id` always 0; recorded *entry into* the volume, not exit; could double count | rewritten: exit through the outer surface, real event ID, kill at surface, meta data |
| `PhaseSpacePrimaryGenerator` | one row per event (correlations lost) | rows grouped by `event_id`, weights kept, errors with line numbers |
| `run_simulation.py` | overwrote the hand-written `macros/run.mac` | macros generated in `build/`, logs and seeds kept, staged mode automated |
| `analyze_results.py`, `check_phase_space.py` | no schema checks, no uncertainties, no capture tally | schema checks, Poisson/standard errors per source history, surface/direction/grouping checks |

# SCALE: Jezebel Fission Source to an Air Detector

## The input, block by block

**CSAS6 (KENO-VI).** Jezebel is a bare sphere of δ-phase plutonium, radius 6.38493 cm, number densities (atoms/b·cm) Pu-239 0.037047, Pu-240 0.0017512, Pu-241 0.00011674, and 0.0013752 for the gallium of the δ-phase alloy — entered in the input as **copper** (`cu`). The geometry holds three spheres in `global unit 1`: region 51 (Jezebel, mixture 1), region 52 (an identical sphere of `dry-air`, mixture 5, centred at $x = 100$ cm — the *detector*), and the void region 53 − 52 − 51 bounded by sphere 53 of radius 114 cm centred at $x = 57$ cm. The `vol=` entries give KENO the exact region volumes ($\frac{4}{3}\pi\, 6.38493^{3} = 1090.33$ cm³) for the flux-per-volume edits. `gen=1525 npg=80000 nsk=25` runs 1500 active generations of 80 000 neutrons ($1.2 \times 10^{8}$ active histories); `nst=6` with `tfx=tfy=tfz=0` and `lnu=80000` starts every neutron of the first generation at the centre. `read grid 1` (12 × 12 × 12 cells over $-7 \le x,y,z \le 7$ cm) and `cds=yes` collect the fission source on a mesh that covers the whole sphere.

**MT2MSM.** Reads `fissionSource.3dmap` and writes the mesh source `fissionSource.msm` (positional input: map file, then the options `1 −1 1`, then the output file — see the MT2MSM chapter of the SCALE manual for their meaning in your version).

**MAVRIC.** The same materials and geometry; the source is the mesh source, sampled only in mixture 1 (`mixture=1 allowResampling`), strength 1, so every tally is **per fission-source neutron**. `noFissions` is essential: the KENO source already contains the multiplication, and letting Monaco create fission neutrons again would count it twice. `regionTally 1` with `unit=1 region=2` is the flux in the second `media` card — the air sphere. $10^{8}$ histories (10 batches of $10^{7}$). The final `=shell` block copies the mesh source back to the run directory.

## Review findings

The input was checked against the geometry and the numbers it implies:

-   **Containment.** Sphere 53 spans $-57 \le x \le 171$ cm and $|y|,|z| \le 114$ cm; Jezebel ($|x| \le 6.4$) and the detector ($93.6 \le x \le 106.4$) are inside. ✓
-   **Mesh.** The grid half-width 7 cm exceeds the radius 6.385 cm. ✓
-   **Region numbering.** Region 2 of unit 1 is the second `media` card, the air sphere. ✓
-   **Biasing.** The `read biasing` block contains only `windowRatio=3.0`. Without a `read importanceMap` block there are no weight windows, so this line has no effect and Monaco runs **analog**. This is acceptable: the detector subtends a fraction
$$\frac{\pi r^{2}}{4\pi d^{2}} = \frac{r^{2}}{4d^{2}} = \frac{6.385^{2}}{4 \times 100^{2}} = 1.0 \times 10^{- 3}$$
of the leaking neutrons, so about $10^{5}$ of the $10^{8}$ histories cross it and the flux has a relative error of a few tenths of a per cent. For a detector further away or behind a shield, add `read definitions` (location, response, `gridGeometry`) and `read importanceMap` (adjoint source at the detector) to run CADIS, as in the MAVRIC manual.
-   **Gallium entered as copper.** In the ICSBEP evaluation PU-MET-FAST-001, 0.0013752 atoms/b·cm is the number density of **gallium**; the input uses `cu` at that density. The effect on $k_{eff}$ is small (about 1 wt % of a medium-mass element in a fast spectrum), but it is a deviation from the benchmark model: use `ga` (or `ga-69`/`ga-71` in the natural ratio 60.1/39.9) if your library provides it \[VERIFY\], or state the substitution when quoting $k_{eff}$.
-   **Library.** `v7-200n47g` is a coupled neutron–gamma library, as MAVRIC requires; KENO uses the same multigroup data, so the two stages are consistent.
-   **To verify for your SCALE version** \[VERIFY\]: the names of the mesh-tally and mesh-source files (`fissionSource.3dmap`, `fissionSource.msm`) and the meaning of the three MT2MSM options.

**Listing —** `prod/scale/jezebel_mavric/detector.inp`

{{CODE:text:../lecture_codes/code/prod/scale/jezebel_mavric/detector.inp}}

# Geant4: Am–Be Source, Lead Capsule and Detectors

## Geometry, materials and source

| component | model |
|---|---|
| world | 1 m air box (`G4_AIR`) |
| capsule | lead (`G4_Pb`) cylindrical shell, cavity $R = 2.5$ cm, $H/2 = 5.0$ cm; outer $R = 3.0$ cm, $H/2 = 5.5$ cm; the cavity is air of the mother volume |
| stations | 0°, 120°, 240° in the $xy$-plane, radius 15 cm |
| He-3 detector | pure He-3, 4 atm, 293.15 K, $\rho = 0.000502$ g/cm³ ($n = 1.00 \times 10^{20}$ cm⁻³); cylinder $r = 0.7$ cm, $H/2 = 1.0$ cm, axis $z$; centre displaced by −1 cm tangentially |
| NaI(Tl) detector | NaI + 0.1 % Tl by mass, 3.67 g/cm³, same cylinder, displaced by +1 cm (surface gap 0.6 cm) |
| source | point, isotropic, neutrons only; energy from `data/ambe_spectrum.csv` sampled as a histogram |
| physics | `QGSP_BIC_HP` (G4NDL high-precision neutrons below 20 MeV) |

The spectrum file is an explicitly labelled **placeholder** (mean 3.89 MeV), not the ISO 8529-1 Am–Be reference spectrum (mean energy about 4.2 MeV, several broad peaks). An Am–Be source also emits the 4.44 MeV photon of ¹²C\* and the 59.5 keV line of Am-241; both are absent, so the NaI volumes see only photons produced by neutron interactions.

## Why the He-3 volumes recorded zero energy

The 100 000-event run reported 306 neutron entries into the three He-3 volumes and exactly 0 MeV deposited in them, while the NaI volumes collected 6.28 MeV in 55 events. The review listed possible causes — wrong material, missing data, scoring error. The numbers say it is none of these: **the detectors are bare**.

The neutrons that reach the detectors are fast: the source emits above 0.125 MeV, and lead ($A = 207$) loses at most $4A/(A + 1)^{2} \approx 2\%$ of the energy per elastic collision. The probability that a neutron crossing a chord $\ell$ of gas interacts is
$$P = 1 - e^{- n\sigma\ell} \approx n\sigma\ell .$$
With $n = 1.0 \times 10^{20}$ cm⁻³, a mean chord $\ell \approx 1.07$ cm (from the ray tracing below) and a *generous* upper bound $\sigma \le 5$ b for the total He-3 cross section above 0.1 MeV, $P \le 5.4 \times 10^{- 4}$. The 306 entries therefore give at most 0.17 expected interactions, and the probability of seeing none is about 85 % or more. Zero is the expected answer.

For thermal neutrons the picture reverses: $\sigma_{n,p}(0.0253\ \text{eV}) = 5333$ b gives $\Sigma = 0.53$ cm⁻¹ and a mean free path of 1.9 cm, so a thermal neutron crossing the 1.4 cm diameter is captured with probability 0.53. That is the **controlled He-3 test** asked for by the review, now built in as `--mode he3test`: a 0.0253 eV pencil beam from the origin to the centre of N_D1 must give about 5 200–5 300 captures in 10 000 events (5 270 ± 50 in the gas; the 15 cm of air remove less than 1 % of the beam), each depositing at most $Q = 0.764$ MeV (proton 0.573 MeV + triton 0.191 MeV; less when one of them reaches the wall). If it does not, the He-3 material or the neutron data are wrong; if it does, the zero in the full run is physics.

The program below checks all of this without Geant4: the gas density, a straight-ray Monte Carlo of the detector entries (which reproduces the reported 95–114 entries per detector), the interaction bound, the thermal capture probability, the reaction kinematics and the mean of the placeholder spectrum. Press **▶ Run**; the arguments are the number of histories and the seed.

**Listing —** `ambe/ambe_he3_check.py`

{{CODE:python:../lecture_codes/code/ambe/ambe_he3_check.py}}

**Consequence for the model.** A He-3 *counter* for an Am–Be field is always used inside a moderator (typically 2–5 cm of polyethylene), which slows the neutrons to thermal energies where the 5333 b cross section acts. To model a neutron detector, add a polyethylene sleeve (with the `G4_POLYETHYLENE` material and the thermal-scattering physics `G4ThermalNeutrons` for `TS_H_of_Polyethylene`, as in the Chapter 7 Geant4 example) and move the NaI volumes so the sleeves do not overlap them.

## Corrections to the application

1.  **Spectrum reader (blocking).** The file has four comment lines and a header. The original reader skipped one line, then `std::stod("energy_MeV")` threw `std::invalid_argument`; `main()` caught it and stopped before the first event. The new reader skips blank, `#` and non-numeric lines, requires strictly increasing energies and non-negative weights, and prints the number of bins and the mean energy.
2.  **Spectrum sampling.** The table was sampled as 43 delta functions. It is now a histogram: bin edges half-way between the centres, the bin chosen from the cumulative distribution (`std::upper_bound`, so zero-weight bins are never chosen) and the energy uniform inside the bin.
3.  **He-3 density.** Computed from $\rho = PM/(RT)$ at the declared 4 atm and 293.15 K.
4.  **Scoring.** Per event and detector: neutron, gamma and other boundary entries; **unique tracks** (a track that leaves and re-enters counts once); **He-3(n,p)T captures** (a neutron step in a He-3 volume whose secondaries include a proton and a triton; incident energy, position and process written to `he3_captures.csv`); deposited energy in total and split into heavy charged particles (p, t, ions), e⁻/e⁺ and other. Crossing records carry the track ID, the entry (post-step) energy and the weight.
5.  **Modes and metadata.** One geometry code for the four modes, so volume names and dimensions cannot drift; `run_metadata.json` records the mode, number of events, Geant4 version, physics list and inputs.

**Listing —** `prod/geant4_ambe/src/main.cc`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/src/main.cc}}

## The staged workflow: phase-space writer and replay

**Stage A** records a particle when a step ends on a geometry boundary, starts in the lead (`LeadCapsulePV`), and ends on the **outer** surface ($\rho = 3.0$ cm or $|z| = 5.5$ cm within 1 µm). The test on the surface matters: the cavity belongs to the mother volume, so a particle leaving the lead *inwards* also passes from the capsule to the world. The particle is then killed, so each outgoing particle is written once and the file is a true outward surface source. At the end of the run `phase_space.csv.meta.json` stores the number of source histories $N_{A}$.

**Stage B** reads the file and puts all rows with the same `event_id` into one Geant4 event, one primary vertex per row, with the recorded energy, position, direction, time and weight. It must be run with `/run/beamOn` equal to the number of events with records (the controller does this), and every tally is divided by $N_{A}$:
$$\text{tally per Am–Be neutron} = \frac{1}{N_{A}}\sum_{\text{Stage B events}} \text{score}.$$

**Validation of the hand-off.** Before Stage B is trusted, compare it with `--mode full` at equal $N_{A}$: entries, unique tracks and NaI deposition per source neutron must agree within the combined statistical errors. The only physics left out by staging is the return of particles from the detectors into the capsule.

**Listing —** `prod/geant4_ambe/include/PhaseSpaceWriter.hh`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/include/PhaseSpaceWriter.hh}}

**Listing —** `prod/geant4_ambe/src/PhaseSpaceWriter.cc`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/src/PhaseSpaceWriter.cc}}

**Listing —** `prod/geant4_ambe/include/PhaseSpacePrimaryGenerator.hh`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/include/PhaseSpacePrimaryGenerator.hh}}

**Listing —** `prod/geant4_ambe/src/PhaseSpacePrimaryGenerator.cc`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/src/PhaseSpacePrimaryGenerator.cc}}

## Build, run and validate

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
python3 python/run_simulation.py --mode he3test --events 10000     # 1. capture test first
python3 python/run_simulation.py --mode full    --events 100000    # 2. single stage
python3 python/run_simulation.py --mode staged  --events 100000    # 3. Stage A + B
```

The validation sequence, in order:

1.  **He-3 capture test** — about 52 % captures in N_D1, heavy-charged deposition ≤ 0.764 MeV with wall-effect shoulders near 0.191 and 0.573 MeV.
2.  **Geometry** — `checkOverlaps` is on for every placement; read the log for overlap warnings; visualise once.
3.  **Source** — the log line "Loaded … mean … MeV" must match the spectrum (3.89 MeV for the placeholder); replace the placeholder by a documented spectrum before any quantitative use.
4.  **Entries** — 95–115 per detector per $10^{5}$ neutrons, as predicted by the ray tracing in "Why the He-3 volumes recorded zero energy".
5.  **Phase space** — `check_phase_space.py` must report 0 invalid rows (outer surface, outward direction, contiguous events, meta data); Stage B must agree with the single-stage run.
6.  **Statistics** — repeat with two seeds and with $4\times$ the histories; errors must fall as $1/\sqrt{N}$.

**Listing —** `prod/geant4_ambe/CMakeLists.txt`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/CMakeLists.txt}}

**Listing —** `prod/geant4_ambe/macros/run.mac`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/macros/run.mac}}

**Listing —** `prod/geant4_ambe/macros/stageA.mac`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/macros/stageA.mac}}

**Listing —** `prod/geant4_ambe/macros/stageB.mac`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/macros/stageB.mac}}

**Listing —** `prod/geant4_ambe/macros/he3_capture_test.mac`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/macros/he3_capture_test.mac}}

**Listing —** `prod/geant4_ambe/data/ambe_spectrum.csv`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/data/ambe_spectrum.csv}}

**Listing —** `prod/geant4_ambe/python/run_simulation.py`

{{CODE:python:../lecture_codes/code/prod/geant4_ambe/python/run_simulation.py}}

**Listing —** `prod/geant4_ambe/python/analyze_results.py`

{{CODE:python:../lecture_codes/code/prod/geant4_ambe/python/analyze_results.py}}

**Listing —** `prod/geant4_ambe/python/check_phase_space.py`

{{CODE:python:../lecture_codes/code/prod/geant4_ambe/python/check_phase_space.py}}

# Limitations and Next Steps

## What the results can and cannot claim

-   **Entries are not counts.** A boundary entry is a geometric event; the unique-track tally removes re-entries but is still not a detector pulse.
-   **Energy deposition is not dose**, and in the NaI volume it is not a pulse-height spectrum: scintillation, light collection, photodetector and electronics are not modelled. Call it "bulk energy deposition".
-   **The source is a placeholder.** Use the ISO 8529-1 Am–Be spectrum or, better, a source-specific at-birth spectrum; the spectrum measured outside a capsule is not the spectrum at birth inside it.
-   **No source photons.** The 4.44 MeV ¹²C\* photon (correlated with the neutron emission) and the 59.5 keV Am-241 line must be added from source-specific yields before the NaI response is compared with a measurement.
-   **No room.** Floor, walls, holder and table return scattered, partly thermalised neutrons; in a real laboratory they — not the direct beam — often dominate the response of a moderated He-3 counter.

## Exercises

**C.1** Using the ray-tracing program, compute the number of entries per $10^{5}$ neutrons for a detector at 30 cm. Check the $1/d^{2}$ law and explain any deviation.

**C.2** Replace the 5 b bound by 10 b. How many He-3 interactions do you now expect in 306 entries, and does the conclusion change?

**C.3** Show that the thermal capture probability along a diameter is $1 - e^{- 2r\Sigma}$ and that the mean over the chords of an isotropic beam is lower. Compute both for $r = 0.7$ cm.

**C.4** In the SCALE input, replace the air sphere at 100 cm by one at 300 cm. How many of the $10^{8}$ MAVRIC histories reach it, and when does CADIS become necessary?

**C.5** Why must Stage B tallies be divided by the number of Stage A histories and not by the number of Stage B events? Give a two-line example in which the two normalisations differ by a factor 1000.
