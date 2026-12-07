# 7.6 What the runs must reproduce — a verification checklist

Before believing any detector number, the licensed user should check:

1.  **Godiva** $k_{eff}$ within about $2\sigma$ of $1.0000 \pm 0.0010$ (benchmark uncertainty \[17\]) for MCNP, OpenMC and KENO-VI with ENDF/B-VII.1 data, and the XSDRNPM $S_{16}$ value within the group-structure error of the Monte Carlo values; monitor the Shannon entropy (OpenMC `entropy_mesh`, MCNP `HSRC`) for a plateau before the first active cycle.
2.  **Spherical symmetry (Problem B).** At each $R$ the five angular detectors must agree within statistics — a free test of geometry, source sampling and tallies.
3.  **Inverse-square law (Problem B).** In vacuum the detector flux is $\phi(R) \approx P_{L}/\left( 4\pi R^{2} \right)$ per fission neutron, with $P_{L}$ the leakage probability. In the one-group model, criticality requires $1 - P_{L} = \Sigma_{a}/\left( \nu\Sigma_{f} \right)$, i.e. $P_{L} = 0.556$, giving $\phi \approx 7.1 \times 10^{- 5}$, $1.8 \times 10^{- 5}$ and $4.4 \times 10^{- 6}$ cm$^{- 2}$ per fission neutron at 25, 50 and 100 cm; the real Godiva should be of the same order, and the ratios between radii must be 4 and 16 to within the finite-detector correction.
4.  **Cell versus point detector (both problems).** F4 and F5 (MCNP), or cell flux and the analytic $1/R^{2}$ value, must agree within statistics.
5.  **Problem A anisotropy.** The fast flux at $\theta = 0{^\circ}$ (through lead) differs from $180{^\circ}$ (through 15 cm of bare polyethylene); the 45° and 135° detectors see the block corners, i.e. longer hydrogen paths ($15\sqrt{2}$ cm) and a softer spectrum. Thermal-group flux must be sensitive to the $S(\alpha,\beta)$ table — run once without it to see how large the error is.
6.  **Code-to-code agreement.** MCNP, OpenMC, Geant4 and MAVRIC for Problem A should agree within combined statistics plus the spread expected from different data libraries and thermal-scattering treatments (typically a few per cent for the thermal He-3 response); the FOM of MAVRIC for detector 11 should be orders of magnitude above analog MCNP.

A blank result table (to be filled by the licensed user) is provided in Exercise 7.1.
