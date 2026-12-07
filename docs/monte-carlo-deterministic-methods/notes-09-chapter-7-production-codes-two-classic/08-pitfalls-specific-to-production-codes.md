# 7.7 Pitfalls specific to production codes

-   **Units.** OpenMC uses eV for the Watt parameters ($a = 1.025 \times 10^{6}$ eV, $b = 2.926 \times 10^{- 6}$ eV$^{- 1}$), MCNP and SCALE use MeV; a unit error moves the source spectrum by a factor of $10^{6}$ and the code still runs.
-   **Density sign in MCNP** (negative = g cm$^{- 3}$, positive = atoms b$^{- 1}$cm$^{- 1}$).
-   **Missing thermal scattering laws** (`MT poly.20t`, `c_H_in_CH2`, `TS_H_of_Polyethylene`): free-gas hydrogen over-predicts thermal up-scattering and distorts the He-3 response.
-   **Library mixing** (e.g. ENDF/B-VII.1 `.80c` with VIII.0 $S(\alpha,\beta)$ tables) — keep one evaluation throughout.
-   **Point detectors near scatterers** have unbounded variance — use an exclusion radius $R_{0}$ or cell tallies.
-   **Geant4 is not a criticality code**: the “$k$” from one generation depends on the assumed starting source; use MCNP/OpenMC/KENO for $k_{eff}$.
-   **Detectors perturb each other.** 15 He-3 spheres are thin absorbers, but a real He-3 tube with polyethylene moderator would not be: each geometry must model the actual detector.
-   **The deep-penetration detector** ($R = 100$ cm behind lead) has the lowest FOM: in analog MCNP/OpenMC it may need weight windows; MAVRIC/CADIS addresses this automatically (Chapter 8).
