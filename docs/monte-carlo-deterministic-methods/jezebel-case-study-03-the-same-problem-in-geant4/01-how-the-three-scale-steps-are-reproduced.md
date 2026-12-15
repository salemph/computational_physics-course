# How the three SCALE steps are reproduced

| SCALE | Geant4 project `prod/geant4_jezebel` |
|---|---|
| KENO-VI with `read grid 1` and `cds=yes` | `jezebel --mode keff`: runs neutron generations one after another. Every fission neutron born in a generation is stored and stopped; the next generation starts from a random selection of the stored ones. $k$ for a generation is the number of fission neutrons born divided by the number started. In the active generations the birth points go onto the same 12 × 12 × 12 mesh and their energies into a spectrum |
| MT2MSM | `python/mt2msm.py`: divides the mesh counts by the total to give the probability of each cell, and does the same for the energy spectrum |
| MAVRIC with `mixture=1 allowResampling`, `noFissions`, `regionTally` | `jezebel --mode fixed`: picks a cell from the mesh probabilities and a point inside it, and draws again if the point is outside Jezebel. The energy comes from the fission spectrum and the direction is isotropic. Fission neutrons are stopped as soon as they are created, and the track length in the air sphere gives the flux, in batches |

The first generation starts at the centre with energies from the Watt spectrum of Pu-239 ($a = 0.966$ MeV, $b = 2.842$ MeV⁻¹, mean $3a/2 + a^{2}b/4 = 2.112$ MeV). Only neutrons are followed, because both the MAVRIC source and the tally are neutron-only. Gammas and recoil nuclei are dropped as soon as they appear, which also makes the runs much faster.

The flux in the air sphere is the track-length estimate

$$\phi = \frac{1}{N\,V}\sum_{\text{steps in the sphere}} w\,\ell ,$$

in neutrons per cm² per source neutron, which is what `regionTally` reports.
