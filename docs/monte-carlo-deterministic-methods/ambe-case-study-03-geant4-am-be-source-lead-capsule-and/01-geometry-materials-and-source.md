# Geometry, materials and source

| component | model |
|---|---|
| world | 1 m air box (`G4_AIR`) |
| capsule | lead (`G4_Pb`) cylindrical shell, cavity $R = 2.5$ cm, $H/2 = 5.0$ cm; outer $R = 3.0$ cm, $H/2 = 5.5$ cm; the cavity is air of the mother volume |
| stations | 0°, 120°, 240° in the $xy$-plane, radius 15 cm |
| He-3 detector | pure He-3, 4 atm, 293.15 K, $\rho = 0.000502$ g/cm³ ($n = 1.00 \times 10^{20}$ cm⁻³); cylinder $r = 0.7$ cm, $H/2 = 1.0$ cm, axis $z$; centre displaced by −1 cm tangentially |
| NaI(Tl) detector | NaI + 0.1 % Tl by mass, 3.67 g/cm³, same cylinder, displaced by +1 cm (surface gap 0.6 cm) |
| source | point, isotropic, neutrons only; energy from `data/ambe_spectrum.csv` sampled as a histogram |
| physics | `QGSP_BIC_HP` (G4NDL high-precision neutrons below 20 MeV) |

The spectrum file is an explicitly labelled **placeholder** (mean 3.89 MeV), not the ISO 8529-1 Am–Be reference spectrum (mean energy about 4.2 MeV, several broad peaks). An Am–Be source also emits the 4.44 MeV photon of ¹²C\* and the 59.5 keV line of Am-241; both are absent, so the NaI volumes see only photons produced by neutron interactions.
