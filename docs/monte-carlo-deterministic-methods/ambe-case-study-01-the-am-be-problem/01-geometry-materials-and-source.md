# Geometry, materials and source

| part | model |
|---|---|
| world | 1 m box of air (`G4_AIR`) |
| capsule | lead shell with closed ends; cavity radius 2.5 cm and half-height 5.0 cm, outside radius 3.0 cm and half-height 5.5 cm. The cavity is filled with the air of the world volume |
| stations | 0°, 120° and 240° in the $xy$-plane, 15 cm from the centre |
| He-3 tube | pure He-3 at 4 atm and 293.15 K, 0.000502 g/cm³ ($1.00 \times 10^{20}$ atoms/cm³); cylinder of radius 0.7 cm and half-length 1.0 cm along $z$, shifted 1 cm sideways |
| NaI(Tl) crystal | NaI with 0.1 % Tl by mass, 3.67 g/cm³; same cylinder, shifted 1 cm the other way (0.6 cm gap between the two) |
| source | point at the centre, isotropic, neutrons only, energies from `data/ambe_spectrum.csv` |
| physics | `QGSP_BIC_HP`, with the high-precision G4NDL neutron data below 20 MeV |

The spectrum file is a placeholder written for testing. Its mean energy is 3.89 MeV, while the ISO 8529-1 reference spectrum for Am–Be has a mean of about 4.2 MeV and several broad peaks. A real Am–Be source also emits the 4.44 MeV gamma from carbon-12 and the 59.5 keV line of Am-241. Neither is in the model, so the only photons the NaI crystals see come from neutron reactions.
