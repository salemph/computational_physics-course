# The Python scripts

`run_simulation.py` used to overwrite the hand-written `macros/run.mac`. It now writes its own macro into `build/`, keeps the Geant4 log, records the seed and uses the Python interpreter it was started with. `analyze_results.py` checks that the CSV files have the expected columns and gives every result per source neutron with its statistical error: $\sqrt{n}/N$ for counts and the standard error of the mean for deposited energy.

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
