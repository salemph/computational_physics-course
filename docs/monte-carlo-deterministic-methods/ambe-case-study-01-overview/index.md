# Overview

This case study reviews and corrects two production-code projects and puts them side by side:

-   a **SCALE** input (`detector.inp`) that chains **CSAS6/KENO-VI → MT2MSM → MAVRIC**: a $k$-eigenvalue calculation of the Jezebel plutonium sphere collects the fission source on a mesh, MT2MSM converts it into a mesh source, and MAVRIC transports that source to a small sphere of air 100 cm away;
-   a **Geant4** application of an **Am–Be neutron source in a lead capsule** seen by three He-3 and three NaI(Tl)-equivalent detectors, with a staged *source → phase space → detector* workflow that borrows the architecture of the SCALE chain.

Both follow the plan of the production-code chapter of the lecture notes (Chapter 7): what the code computes, how the input is built, what was wrong, how it was fixed, and how the result must be checked before it is believed.

```{admonition} Status of the codes
:class: note
The SCALE input was checked card by card; it is consistent and needed no syntax change (comments were added; one modelling substitution — gallium entered as copper — is flagged). The Geant4 sources were **compiled** (syntax and type check, `g++ -std=c++17 -Wall -Wextra`) against the Geant4 11.3.2 headers with zero errors and zero warnings — the original phase-space writer did **not** compile. Neither code could be **run** here: SCALE is licence-controlled and the Geant4 neutron data (G4NDL) were not available. The Python scripts were run on synthetic output files, and the independent check in "Why the He-3 volumes recorded zero energy" runs in your browser.
```

```{toctree}
:maxdepth: 1
:titlesonly:

01-the-staged-workflow-in-scale-and-in
02-summary-of-the-review
```
