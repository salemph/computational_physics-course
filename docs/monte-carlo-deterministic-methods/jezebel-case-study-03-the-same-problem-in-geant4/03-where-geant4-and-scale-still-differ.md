# Where Geant4 and SCALE still differ

-   **Data.** Continuous-energy G4NDL against the 200-group `v7-200n47g` library.
-   **Variance reduction.** Geant4 does not use implicit capture or weight windows, so both steps are analog. Since the SCALE run was analog too after the biasing block was removed, this matters only for the KENO step.
-   **How the source is collected.** KENO collects the fission source with track-length weights, while here every fission neutron born is one point. Both give the same distribution once enough neutrons have been run.
-   **Space and energy.** The mesh source uses one fission spectrum for every cell, as a standard MT2MSM conversion does. In a bare fast sphere the spectrum barely changes with position.
-   **Air.** `G4_AIR` replaces SCALE `dry-air`. The small difference in density makes no difference to the flux in such a thin sphere.
