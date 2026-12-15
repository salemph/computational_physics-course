# The Am–Be Problem

An Am–Be neutron source sits at the centre of a small lead capsule. Three detector stations are placed 15 cm away, at 0°, 120° and 240°, and each station holds a He-3 gas tube and a NaI(Tl) crystal side by side. The model was written in Geant4 11.4.1 with the `QGSP_BIC_HP` physics list and run for 100,000 source neutrons.

The run finished without problems, but one result looked wrong: 306 neutrons entered the three He-3 tubes and not one of them left any energy. This case study goes through the code, finds out why, fixes the errors that turned up along the way and lists what still has to be done before the model can be compared with a measurement.

```{admonition} What has been checked
:class: note
All the C++ was compiled against the Geant4 11.3.2 headers (`g++ -std=c++17 -Wall -Wextra`) with no errors or warnings. The program could not be run here because the Geant4 neutron data (G4NDL) were not available, so the Geant4 numbers on these pages are the ones from the original run. The Python scripts were tested on dummy output files, and the check program on the second page runs in your browser.
```

```{toctree}
:maxdepth: 1
:titlesonly:

01-geometry-materials-and-source
02-results-of-the-100-000-event-run
```
