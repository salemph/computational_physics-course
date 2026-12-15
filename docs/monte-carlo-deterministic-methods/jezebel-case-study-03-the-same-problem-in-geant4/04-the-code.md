# The code

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
python3 python/run_jezebel.py                         # 250 x 20 000 neutrons, 10 x 10^6 histories
python3 python/run_jezebel.py --npg 80000 --gen 1525 --nsk 25 --per-batch 10000000   # SCALE sizes
python3 python/run_jezebel.py --cu                    # copper, as in the old input
```

**Listing —** `prod/geant4_jezebel/src/main.cc`

```{runcode} text
:file: mc/code/prod/geant4_jezebel/src/main.cc
:norun:
```

**Listing —** `prod/geant4_jezebel/python/mt2msm.py`

```{runcode} python
:file: mc/code/prod/geant4_jezebel/python/mt2msm.py
:norun:
```

**Listing —** `prod/geant4_jezebel/python/analyze_jezebel.py`

```{runcode} python
:file: mc/code/prod/geant4_jezebel/python/analyze_jezebel.py
:norun:
```

**Listing —** `prod/geant4_jezebel/python/run_jezebel.py`

```{runcode} python
:file: mc/code/prod/geant4_jezebel/python/run_jezebel.py
:norun:
```

**Listing —** `prod/geant4_jezebel/CMakeLists.txt`

```{runcode} text
:file: mc/code/prod/geant4_jezebel/CMakeLists.txt
:norun:
```

**Listing —** `prod/geant4_jezebel/macros/jezebel.mac`

```{runcode} text
:file: mc/code/prod/geant4_jezebel/macros/jezebel.mac
:norun:
```
