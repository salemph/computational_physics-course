---
title: "Case Study 2 — Jezebel with a Detector: SCALE (KENO-VI, MT2MSM, MAVRIC) and Geant4"
---

# The Jezebel Problem

Jezebel is a bare sphere of plutonium, 6.385 cm in radius, and one of the best known fast critical benchmarks (PU-MET-FAST-001). In this study a small sphere of air of the same size is placed 100 cm away, and we want the neutron flux in it.

The SCALE input `detector.inp` solves this in three steps:

1.  **CSAS6 / KENO-VI** runs the criticality calculation. Besides $k_{eff}$ it records where the fission neutrons are born, on a 12 × 12 × 12 mesh.
2.  **MT2MSM** turns that mesh into a source file that MAVRIC can read.
3.  **MAVRIC** runs a fixed-source calculation from that source, with fission switched off, and scores the flux in the air sphere.

Splitting the work this way makes sense. The fission source is a property of the critical sphere and is found once by the eigenvalue calculation; the flux at the detector is then an ordinary fixed-source problem. Fission must be switched off in the second step because the KENO source already includes every generation of fission. Letting MAVRIC create fission neutrons again would count them twice.

The second chapter goes through the SCALE input and the two errors that were fixed in it. The third chapter is a Geant4 version of the same three steps. Geant4 has no criticality solver, so the KENO step is written out by hand as a loop over neutron generations.

```{admonition} What has been checked
:class: note
SCALE is licence-controlled and was not run here; the input was checked card by card. The Geant4 code compiles against the Geant4 11.3.2 headers with no errors or warnings, but it was not run, because the neutron data library G4NDL was not available. The Python scripts were tested on dummy output files. The check program in the third chapter runs in your browser.
```

## The geometry

| region | SCALE | contents |
|---|---|---|
| 51 | sphere, r = 6.38493 cm, at the origin | Jezebel: Pu-239 0.037047, Pu-240 0.0017512, Pu-241 0.00011674, Ga 0.0013752 atoms/b·cm (15.61 g/cm³) |
| 52 | sphere, r = 6.38493 cm, centre $x = 100$ cm | dry air: the "detector" |
| 53 | sphere, r = 114 cm, centre $x = 57$ cm, minus 51 and 52 | void; vacuum outside |

The boundary sphere reaches from $x = -57$ to $171$ cm and 114 cm in $y$ and $z$, so both small spheres fit inside with plenty of room. Both have the volume $\frac{4}{3}\pi\, 6.38493^{3} = 1090.33$ cm³, the `vol=` value in the input.

# The SCALE Input

## Block by block

**CSAS6 (KENO-VI).** The composition block gives the four nuclides of the alloy and `dry-air` as mixture 5. `gen=1525 npg=80000 nsk=25` runs 1525 generations of 80,000 neutrons and throws away the first 25, which leaves $1.2 \times 10^{8}$ active histories. `nst=6` with `tfx=tfy=tfz=0` and `lnu=80000` starts every neutron of the first generation at the centre. `read grid 1` defines the mesh (12 cells over $-7 \le x,y,z \le 7$ cm, which covers the whole sphere) and `cds=yes` tells KENO to collect the fission source on it.

**MT2MSM.** This step reads `fissionSource.3dmap` and writes the mesh source `fissionSource.msm`. Its input is positional: the map file, three options, then the output file. Check the meaning of the options in the MT2MSM chapter of the manual for your SCALE version.

**MAVRIC.** The materials and geometry are the same. The source is the mesh source, sampled only inside mixture 1 (`mixture=1 allowResampling`). If a point falls in a mesh cell outside the sphere, it is drawn again. With `strength=1.0` every result is per fission-source neutron. `noFissions` treats fission as absorption, for the reason given above. `regionTally 1` with `unit=1 region=2` scores the flux in the second `media` entry, which is the air sphere. The run uses 10 batches of $10^{7}$ histories. A last `=shell` step copies the mesh source back to the working directory.

## Errors found and fixed

**Gallium entered as copper.** In the benchmark the 0.0013752 atoms/b·cm is the gallium that stabilises the δ phase of plutonium, about 1 % by weight. The input had it as `cu`. The effect on $k_{eff}$ is small, but it is not the benchmark composition, so both composition blocks now use `ga`. The density with gallium is 15.61 g/cm³, the benchmark value.

**A biasing block that did nothing.** `read biasing` contained only `windowRatio=3.0`. A window ratio sets the width of weight windows, but without an importance map there are no weight windows, so the line had no effect and Monaco was running analog anyway. The block has been removed. Analog is fine for this geometry. The air sphere covers a fraction

$$\frac{\pi r^{2}}{4\pi d^{2}} = \frac{r^{2}}{4d^{2}} = \frac{6.385^{2}}{4 \times 100^{2}} = 1.0 \times 10^{- 3}$$

of all directions, so about $10^{5}$ of the $10^{8}$ histories reach it and the flux comes out with an error of a few tenths of a per cent. For a detector much further away, or behind a shield, you would add `read definitions` and `read importanceMap` blocks so that MAVRIC can build an importance map with CADIS.

**Checked and left as they were.** The `vol=` values, the boundary sphere, the mesh coverage, the start data, the region number of the tally, `noFissions`, and the library: `v7-200n47g` is a coupled neutron–gamma library, which MAVRIC needs, and KENO uses the same group data, so the two steps are consistent.

**Listing —** `prod/scale/jezebel_mavric/detector.inp`

{{CODE:text:../lecture_codes/code/prod/scale/jezebel_mavric/detector.inp}}

# The Same Problem in Geant4

## How the three SCALE steps are reproduced

| SCALE | Geant4 project `prod/geant4_jezebel` |
|---|---|
| KENO-VI with `read grid 1` and `cds=yes` | `jezebel --mode keff`: runs neutron generations one after another. Every fission neutron born in a generation is stored and stopped; the next generation starts from a random selection of the stored ones. $k$ for a generation is the number of fission neutrons born divided by the number started. In the active generations the birth points go onto the same 12 × 12 × 12 mesh and their energies into a spectrum |
| MT2MSM | `python/mt2msm.py`: divides the mesh counts by the total to give the probability of each cell, and does the same for the energy spectrum |
| MAVRIC with `mixture=1 allowResampling`, `noFissions`, `regionTally` | `jezebel --mode fixed`: picks a cell from the mesh probabilities and a point inside it, and draws again if the point is outside Jezebel. The energy comes from the fission spectrum and the direction is isotropic. Fission neutrons are stopped as soon as they are created, and the track length in the air sphere gives the flux, in batches |

The first generation starts at the centre with energies from the Watt spectrum of Pu-239 ($a = 0.966$ MeV, $b = 2.842$ MeV⁻¹, mean $3a/2 + a^{2}b/4 = 2.112$ MeV). Only neutrons are followed, because both the MAVRIC source and the tally are neutron-only. Gammas and recoil nuclei are dropped as soon as they appear, which also makes the runs much faster.

The flux in the air sphere is the track-length estimate

$$\phi = \frac{1}{N\,V}\sum_{\text{steps in the sphere}} w\,\ell ,$$

in neutrons per cm² per source neutron, which is what `regionTally` reports.

## What should come out

-   **$k_{eff}$.** The benchmark value is $1.0000 \pm 0.0020$. Geant4 uses the continuous-energy G4NDL data and SCALE here uses 200 energy groups, so a difference of a few tenths of a per cent between the two is normal. The error printed by the program ignores the correlation between generations. `analyze_jezebel.py` also works it out from blocks of ten generations, which is more honest.
-   **Fission source.** Its centre should be at the origin, and the mean energy of the fission neutrons should be about 2.1 MeV.
-   **Flux.** Because the air sphere is small and far away, the flux in it is very close to (neutrons leaking from Jezebel per source neutron) × $1/(4\pi d^{2})$, with $1/(4\pi d^{2}) = 7.96 \times 10^{- 6}$ cm⁻². Dividing the Geant4 or MAVRIC flux by this number gives the leakage, which is a good physical check.

The program below checks these numbers by hand: the density with gallium and with copper, the Watt sampler used in the Geant4 code (sample mean against the exact mean), and the flux per leaking neutron in the air sphere from a straight-line Monte Carlo.

**Listing —** `jezebel/jezebel_check.py`

{{CODE:python:../lecture_codes/code/jezebel/jezebel_check.py}}

## Where Geant4 and SCALE still differ

-   **Data.** Continuous-energy G4NDL against the 200-group `v7-200n47g` library.
-   **Variance reduction.** Geant4 does not use implicit capture or weight windows, so both steps are analog. Since the SCALE run was analog too after the biasing block was removed, this matters only for the KENO step.
-   **How the source is collected.** KENO collects the fission source with track-length weights, while here every fission neutron born is one point. Both give the same distribution once enough neutrons have been run.
-   **Space and energy.** The mesh source uses one fission spectrum for every cell, as a standard MT2MSM conversion does. In a bare fast sphere the spectrum barely changes with position.
-   **Air.** `G4_AIR` replaces SCALE `dry-air`. The small difference in density makes no difference to the flux in such a thin sphere.

## The code

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
python3 python/run_jezebel.py                         # 250 x 20 000 neutrons, 10 x 10^6 histories
python3 python/run_jezebel.py --npg 80000 --gen 1525 --nsk 25 --per-batch 10000000   # SCALE sizes
python3 python/run_jezebel.py --cu                    # copper, as in the old input
```

**Listing —** `prod/geant4_jezebel/src/main.cc`

{{CODE:text:../lecture_codes/code/prod/geant4_jezebel/src/main.cc}}

**Listing —** `prod/geant4_jezebel/python/mt2msm.py`

{{CODE:python:../lecture_codes/code/prod/geant4_jezebel/python/mt2msm.py}}

**Listing —** `prod/geant4_jezebel/python/analyze_jezebel.py`

{{CODE:python:../lecture_codes/code/prod/geant4_jezebel/python/analyze_jezebel.py}}

**Listing —** `prod/geant4_jezebel/python/run_jezebel.py`

{{CODE:python:../lecture_codes/code/prod/geant4_jezebel/python/run_jezebel.py}}

**Listing —** `prod/geant4_jezebel/CMakeLists.txt`

{{CODE:text:../lecture_codes/code/prod/geant4_jezebel/CMakeLists.txt}}

**Listing —** `prod/geant4_jezebel/macros/jezebel.mac`

{{CODE:text:../lecture_codes/code/prod/geant4_jezebel/macros/jezebel.mac}}

# Jezebel Exercises

## Questions

**C2.1** Move the air sphere to 300 cm. How many of the $10^{8}$ MAVRIC histories reach it now, and at what distance would you switch to CADIS?

**C2.2** Explain, with the generation picture of Chapter 1, why MAVRIC must run with `noFissions` when its source comes from KENO. What would the flux be, roughly, if fission were left on in a sphere with $k_{eff}$ close to 1?

**C2.3** The Geant4 $k$ error from single generations is smaller than the one from blocks of ten generations. Why, and which one would you quote?

**C2.4** Run the Geant4 code with `--cu` and without it. Is the difference in $k_{eff}$ larger than the statistical error?
