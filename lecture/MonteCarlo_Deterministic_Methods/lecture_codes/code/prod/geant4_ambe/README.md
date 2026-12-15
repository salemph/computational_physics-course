# Am-Be neutron source in a lead capsule — Geant4 (single-stage and staged)

One Geant4 application (Geant4 11.x, `QGSP_BIC_HP`, sequential) with four modes:

| mode | geometry | source | purpose |
|---|---|---|---|
| `full` | capsule + 6 detectors | Am-Be, isotropic, tabulated spectrum | original end-to-end run |
| `stageA` | capsule only | Am-Be | write the phase space leaving the capsule (KENO-VI/MT2MSM analogue) |
| `stageB` | detectors only | phase-space replay | detector transport (MAVRIC analogue) |
| `he3test` | detectors only | 0.0253 eV beam at N_D1 | controlled He-3 capture test |

Geometry: lead shell R = 2.5/3.0 cm, half-height 5.0/5.5 cm; three stations at 0°, 120°,
240° and 15 cm; at each station a He-3 cylinder (4 atm, 293.15 K, 0.000502 g/cm³) and a
NaI(Tl)-equivalent cylinder (3.67 g/cm³), both r = 0.7 cm, half-length 1.0 cm, displaced
tangentially by ∓1 cm.

## Build and run

```bash
geant4-config --version; echo "$G4NEUTRONHPDATA"      # G4NDL is required by QGSP_BIC_HP
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
./build/neutron_capsule macros/run.mac --mode full
./build/neutron_capsule macros/he3_capture_test.mac --mode he3test
python3 python/analyze_results.py --results results/full
```

or let the controller build, run and analyse (macros are generated in `build/`):

```bash
python3 python/run_simulation.py --mode full    --events 100000 --seed 1234567
python3 python/run_simulation.py --mode staged  --events 100000 --seed 1234567
python3 python/run_simulation.py --mode he3test --events 10000
```

Run from the project root (the spectrum path is relative). Outputs go to
`results/<mode>/`: `detector_events.csv` (one row per event and detector: entries,
unique tracks, He-3 captures, deposited energy split into heavy charged / e± / other),
`detector_crossings.csv`, `he3_captures.csv`, `run_metadata.json`, `geant4.log`
(controller), and the summary/plots of `analyze_results.py`. Stage A writes
`results/stageA/phase_space.csv` and `phase_space.csv.meta.json`; Stage B tallies are
normalised by `source_histories` of that file.

## What the results mean

* The He-3 volumes are **bare**. The neutrons reaching them are fast, and the
  probability that a fast neutron interacts in 1 cm of 4 atm He-3 is below 10⁻³: zero
  He-3 energy in the 100 000-event run is the expected result. Thermal neutrons are
  captured (`he3test`: ~52 % per pass). A real He-3 counter needs a moderator.
* Boundary entries are not unique particles and not pulses; deposited energy is not
  dose; the NaI(Tl) number is bulk energy deposition, not a pulse-height spectrum.
* `data/ambe_spectrum.csv` is a **placeholder**, not ISO 8529-1. The source emits
  neutrons only (no 4.44 MeV or Am-241 photons).
