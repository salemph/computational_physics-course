---
title: "Case Study 1 — Am–Be Source in a Lead Capsule with He-3 and NaI Detectors (Geant4)"
---

# The Am–Be Problem

An Am–Be neutron source sits at the centre of a small lead capsule. Three detector stations are placed 15 cm away, at 0°, 120° and 240°, and each station holds a He-3 gas tube and a NaI(Tl) crystal side by side. The model was written in Geant4 11.4.1 with the `QGSP_BIC_HP` physics list and run for 100,000 source neutrons.

The run finished without problems, but one result looked wrong: 306 neutrons entered the three He-3 tubes and not one of them left any energy. This case study goes through the code, finds out why, fixes the errors that turned up along the way and lists what still has to be done before the model can be compared with a measurement.

```{admonition} What has been checked
:class: note
All the C++ was compiled against the Geant4 11.3.2 headers (`g++ -std=c++17 -Wall -Wextra`) with no errors or warnings. The program could not be run here because the Geant4 neutron data (G4NDL) were not available, so the Geant4 numbers on these pages are the ones from the original run. The Python scripts were tested on dummy output files, and the check program on the second page runs in your browser.
```

## Geometry, materials and source

| part | model |
|---|---|
| world | 1 m box of air (`G4_AIR`) |
| capsule | lead shell with closed ends; cavity radius 2.5 cm and half-height 5.0 cm, outside radius 3.0 cm and half-height 5.5 cm. The cavity is filled with the air of the world volume |
| stations | 0°, 120° and 240° in the $xy$-plane, 15 cm from the centre |
| He-3 tube | pure He-3 at 4 atm and 293.15 K, 0.000502 g/cm³ ($1.00 \times 10^{20}$ atoms/cm³); cylinder of radius 0.7 cm and half-length 1.0 cm along $z$, shifted 1 cm sideways |
| NaI(Tl) crystal | NaI with 0.1 % Tl by mass, 3.67 g/cm³; same cylinder, shifted 1 cm the other way (0.6 cm gap between the two) |
| source | point at the centre, isotropic, neutrons only, energies from `data/ambe_spectrum.csv` |
| physics | `QGSP_BIC_HP`, with the high-precision G4NDL neutron data below 20 MeV |

The spectrum file is a placeholder written for testing. Its mean energy is 3.89 MeV, while the ISO 8529-1 reference spectrum for Am–Be has a mean of about 4.2 MeV and several broad peaks. A real Am–Be source also emits the 4.44 MeV gamma from carbon-12 and the 59.5 keV line of Am-241. Neither is in the model, so the only photons the NaI crystals see come from neutron reactions.

## Results of the 100,000-event run

| detector | neutron entries | gamma entries | energy deposited | events with energy |
|---|---|---|---|---|
| N_D1 (He-3) | 113 | 6 | 0 MeV | 0 |
| N_D2 (He-3) | 95 | 2 | 0 MeV | 0 |
| N_D3 (He-3) | 98 | 6 | 0 MeV | 0 |
| G_D1 (NaI) | 111 | 7 | 2.054 MeV | 18 |
| G_D2 (NaI) | 114 | 5 | 1.872 MeV | 18 |
| G_D3 (NaI) | 104 | 8 | 2.350 MeV | 19 |

There were 670 entries in all: 635 neutrons, 34 gammas and one electron. The two output files agree with each other. The names N_D and G_D refer to the detector volume, not to the particle, so a neutron entering G_D1 is counted there. An "entry" is a crossing of the surface: a particle that leaves and comes back is counted twice.

# Why the He-3 Tubes Recorded No Energy

## Working it out

When He-3 captures a neutron, ³He(n,p)³H, the proton and triton share 0.764 MeV and most of it stays in the gas. So the real question is whether any captures should have happened.

There were several possible explanations: a wrong He-3 material, missing neutron data, a misplaced volume, a scoring bug, or simply too few interactions. Reading the code rules out the first four. He-3 is defined as a pure ³He element (only its density was slightly off, see the next chapter), the tubes are where the report says, and the energy deposit is summed over every step inside them.

That leaves the physics. The neutrons that reach the tubes are fast. The source emits nothing below 0.125 MeV, a neutron loses at most $4A/(A + 1)^{2} \approx 2\%$ of its energy in an elastic collision with lead ($A = 207$), and there is no moderator anywhere in the model. For a neutron crossing a path $\ell$ through the gas, the chance of an interaction is

$$P = 1 - e^{- n\sigma\ell} \approx n\sigma\ell .$$

Take $n = 1.00 \times 10^{20}$ cm⁻³, an average path of 1.07 cm (from the ray tracing below) and a deliberately high cross section of 5 b. Then $P \le 5.4 \times 10^{- 4}$ per neutron. Over 306 entries that is at most 0.17 interactions, so zero is what you should see at least 85 % of the time.

Thermal neutrons behave very differently. At 0.0253 eV the capture cross section is 5333 b, which gives $\Sigma = 0.53$ cm⁻¹ and a mean free path of 1.9 cm. A thermal neutron crossing the 1.4 cm tube along a diameter is captured about half the time. This is the basis of the new capture test (`--mode he3test`). It sends 10,000 thermal neutrons from the centre at N_D1 and should give 5,200 to 5,300 captures; the 15 cm of air takes out less than 1 % of the beam. Each capture deposits up to 0.764 MeV: 0.573 MeV for the proton and 0.191 MeV for the triton, less when one of them reaches the wall. If the test fails, something is wrong with the He-3 material or the neutron data. If it passes, the zero in the full run is simply physics.

The program below does all of these checks without Geant4. It works out the gas density, traces straight lines from the source to count how many neutrons should enter each detector (about 99 per 100,000, against 95 to 114 in the run), and works out the interaction limit, the thermal capture probability, the reaction energies and the mean of the placeholder spectrum. Press **▶ Run**. The arguments are the number of histories and the random seed.

**Listing —** `ambe/ambe_he3_check.py`

{{CODE:python:../lecture_codes/code/ambe/ambe_he3_check.py}}

## What this means for the model

A He-3 counter used with an Am–Be source always sits inside a moderator, usually 2 to 5 cm of polyethylene, which slows the neutrons down to the energies where the 5333 b cross section works. To model a real counter, put a polyethylene sleeve around each tube (`G4_POLYETHYLENE`, with the `G4ThermalNeutrons` thermal-scattering physics for `TS_H_of_Polyethylene`, as in the Geant4 example of Chapter 7), and move the NaI crystals so the sleeves do not overlap them.

# Errors Found in the Code and the Fixes

## The changes to main.cc

1.  **Spectrum reader.** This was the most serious error, because it stopped the program. The spectrum file starts with four comment lines and a header line. The reader skipped only the first line and then tried to read the text `energy_MeV` as a number. `std::stod` threw an exception and `main()` stopped before the first event. The new reader skips comments, blank lines and text, checks that the energies increase and that no weight is negative, and prints the number of bins and the mean energy.
2.  **Spectrum sampling.** Each listed energy was used as an exact value, so only 43 different energies were ever produced. The values are now treated as bin centres, with bin edges half-way between them. A bin is chosen from the cumulative distribution and the energy is sampled within it. `std::upper_bound` is used, so an empty bin can never be picked.
3.  **He-3 density.** 0.000537 g/cm³ is the density of He-3 at 4 atm and 0 °C, but the material was declared at 293.15 K. The density is now worked out from $\rho = PM/(RT)$ at the declared pressure and temperature, which gives 0.000502 g/cm³.
4.  **Scoring.** Entries, distinct particles and deposited energy were mixed together, and captures were not counted. For each event and detector the code now writes the entries by particle type, the number of distinct tracks (a particle that re-enters counts once), the number of He-3(n,p)T captures, and the deposited energy split into heavy charged particles (protons, tritons, ions), electrons and positrons, and the rest. A capture is a neutron step in a He-3 volume that produces a proton and a triton. Each one is also listed in `he3_captures.csv` with the neutron energy and the position. The energy of an entering particle is now taken at the surface, and each crossing record carries the track number.
5.  **Capture test and run record.** The thermal-beam test uses the same geometry code as the full model, so names and sizes cannot drift apart. Every run writes `run_metadata.json` with the mode, number of events, Geant4 version, physics list and input files.

**Listing —** `prod/geant4_ambe/src/main.cc`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/src/main.cc}}

## The Python scripts

`run_simulation.py` used to overwrite the hand-written `macros/run.mac`. It now writes its own macro into `build/`, keeps the Geant4 log, records the seed and uses the Python interpreter it was started with. `analyze_results.py` checks that the CSV files have the expected columns and gives every result per source neutron with its statistical error: $\sqrt{n}/N$ for counts and the standard error of the mean for deposited energy.

**Listing —** `prod/geant4_ambe/python/run_simulation.py`

{{CODE:python:../lecture_codes/code/prod/geant4_ambe/python/run_simulation.py}}

**Listing —** `prod/geant4_ambe/python/analyze_results.py`

{{CODE:python:../lecture_codes/code/prod/geant4_ambe/python/analyze_results.py}}

## Build, macros and data

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
python3 python/run_simulation.py --mode he3test --events 10000     # capture test first
python3 python/run_simulation.py --mode full    --events 100000    # then the full model
```

Run everything from the project folder, because the spectrum file is read with a relative path.

**Listing —** `prod/geant4_ambe/CMakeLists.txt`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/CMakeLists.txt}}

**Listing —** `prod/geant4_ambe/macros/run.mac`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/macros/run.mac}}

**Listing —** `prod/geant4_ambe/macros/he3_capture_test.mac`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/macros/he3_capture_test.mac}}

**Listing —** `prod/geant4_ambe/data/ambe_spectrum.csv`

{{CODE:text:../lecture_codes/code/prod/geant4_ambe/data/ambe_spectrum.csv}}

# Before Using the Results

## Checks, in order

1.  **Capture test.** About 52 % of the thermal neutrons should be captured in N_D1, each depositing up to 0.764 MeV, with steps in the spectrum near 0.191 and 0.573 MeV.
2.  **Geometry.** Every placement has the overlap check switched on. Read the warnings in the log and look at a picture of the geometry once.
3.  **Source.** The line "Loaded … mean … MeV" in the log must match the spectrum file (3.89 MeV for the placeholder). Replace the placeholder with a documented spectrum before using any number quantitatively.
4.  **Entries.** Expect 95 to 115 per detector for 100,000 neutrons, as the ray tracing predicts.
5.  **Statistics.** Repeat the run with two seeds and with four times the histories. The errors should fall as $1/\sqrt{N}$.

## What the model can and cannot tell you

-   An entry is not a count in a detector. The distinct-track tally removes re-entries, but it is still not a pulse.
-   Deposited energy is not dose. In the NaI crystals it is also not a pulse-height spectrum, because light production, light collection and electronics are not modelled.
-   The source is a placeholder. Use the ISO 8529-1 spectrum or, better, one measured or calculated for the actual source. The spectrum measured outside a capsule is not the spectrum at birth inside it.
-   There are no source gammas. The 4.44 MeV gamma and the 59.5 keV line need source-specific yields before the NaI results can be compared with a measurement.
-   There is no room. Walls, floor and supports send back slowed-down neutrons, and in a real laboratory these often dominate the count of a moderated He-3 counter.

## Exercises

**C1.1** Use the ray-tracing program to find the number of entries per $10^{5}$ neutrons for a detector at 30 cm. Check the $1/d^{2}$ law and explain any difference.

**C1.2** Replace the 5 b limit by 10 b. How many He-3 interactions would you now expect in 306 entries, and does the conclusion change?

**C1.3** Show that the thermal capture probability along a diameter is $1 - e^{- 2r\Sigma}$, and that the average over all paths through the tube is lower. Work out both for $r = 0.7$ cm.

**C1.4** Add a 3 cm polyethylene sleeve around N_D1 and estimate, using the thermal capture probability, roughly how much the capture rate should rise.
