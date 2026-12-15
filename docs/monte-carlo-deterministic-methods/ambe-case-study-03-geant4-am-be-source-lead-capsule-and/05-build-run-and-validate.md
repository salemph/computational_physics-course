# Build, run and validate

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

```{runcode} text
:file: mc/code/prod/geant4_ambe/CMakeLists.txt
:norun:
```

**Listing —** `prod/geant4_ambe/macros/run.mac`

```{runcode} text
:file: mc/code/prod/geant4_ambe/macros/run.mac
:norun:
```

**Listing —** `prod/geant4_ambe/macros/stageA.mac`

```{runcode} text
:file: mc/code/prod/geant4_ambe/macros/stageA.mac
:norun:
```

**Listing —** `prod/geant4_ambe/macros/stageB.mac`

```{runcode} text
:file: mc/code/prod/geant4_ambe/macros/stageB.mac
:norun:
```

**Listing —** `prod/geant4_ambe/macros/he3_capture_test.mac`

```{runcode} text
:file: mc/code/prod/geant4_ambe/macros/he3_capture_test.mac
:norun:
```

**Listing —** `prod/geant4_ambe/data/ambe_spectrum.csv`

```{runcode} text
:file: mc/code/prod/geant4_ambe/data/ambe_spectrum.csv
:norun:
```

**Listing —** `prod/geant4_ambe/python/run_simulation.py`

```{runcode} python
:file: mc/code/prod/geant4_ambe/python/run_simulation.py
:norun:
```

**Listing —** `prod/geant4_ambe/python/analyze_results.py`

```{runcode} python
:file: mc/code/prod/geant4_ambe/python/analyze_results.py
:norun:
```

**Listing —** `prod/geant4_ambe/python/check_phase_space.py`

```{runcode} python
:file: mc/code/prod/geant4_ambe/python/check_phase_space.py
:norun:
```
