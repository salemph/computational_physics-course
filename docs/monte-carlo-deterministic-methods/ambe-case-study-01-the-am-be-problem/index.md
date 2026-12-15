# The Am–Be Problem

An Am–Be neutron source sits at the centre of a small lead capsule. Three detector stations are placed 15 cm away, at 0°, 120° and 240°, and each station holds a He-3 gas tube and a NaI(Tl) crystal side by side. The model was written in Geant4 11.4.1 with the `QGSP_BIC_HP` physics list and run for 100,000 source neutrons.

The run finished without problems, but one result looked wrong: 306 neutrons entered the three He-3 tubes and not one of them left any energy. This case study goes through the code, finds out why, fixes the errors that turned up along the way and lists what still has to be done before the model can be compared with a measurement.

```{admonition} Status of the code
:class: note
The corrected C++ compiles with no errors or warnings against the Geant4 11.3 headers (`g++ -std=c++17 -Wall -Wextra`) but has not yet been re-run, so the Geant4 numbers on these pages are those of the original 100,000-event run. The check program on the second page runs in your browser.
```

```{toctree}
:maxdepth: 1
:titlesonly:

01-geometry-materials-and-source
02-results-of-the-100-000-event-run
```
