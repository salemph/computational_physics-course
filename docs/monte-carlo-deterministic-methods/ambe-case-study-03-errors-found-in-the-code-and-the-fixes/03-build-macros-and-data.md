# Build, macros and data

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
python3 python/run_simulation.py --mode he3test --events 10000     # capture test first
python3 python/run_simulation.py --mode full    --events 100000    # then the full model
```

Run everything from the project folder, because the spectrum file is read with a relative path.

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
