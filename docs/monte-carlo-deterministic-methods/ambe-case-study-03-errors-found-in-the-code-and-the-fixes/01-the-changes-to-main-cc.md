# The changes to main.cc

1.  **Spectrum reader.** This was the most serious error, because it stopped the program. The spectrum file starts with four comment lines and a header line. The reader skipped only the first line and then tried to read the text `energy_MeV` as a number. `std::stod` threw an exception and `main()` stopped before the first event. The new reader skips comments, blank lines and text, checks that the energies increase and that no weight is negative, and prints the number of bins and the mean energy.
2.  **Spectrum sampling.** Each listed energy was used as an exact value, so only 43 different energies were ever produced. The values are now treated as bin centres, with bin edges half-way between them. A bin is chosen from the cumulative distribution and the energy is sampled within it. `std::upper_bound` is used, so an empty bin can never be picked.
3.  **He-3 density.** 0.000537 g/cm³ is the density of He-3 at 4 atm and 0 °C, but the material was declared at 293.15 K. The density is now worked out from $\rho = PM/(RT)$ at the declared pressure and temperature, which gives 0.000502 g/cm³.
4.  **Scoring.** Entries, distinct particles and deposited energy were mixed together, and captures were not counted. For each event and detector the code now writes the entries by particle type, the number of distinct tracks (a particle that re-enters counts once), the number of He-3(n,p)T captures, and the deposited energy split into heavy charged particles (protons, tritons, ions), electrons and positrons, and the rest. A capture is a neutron step in a He-3 volume that produces a proton and a triton. Each one is also listed in `he3_captures.csv` with the neutron energy and the position. The energy of an entering particle is now taken at the surface, and each crossing record carries the track number.
5.  **Capture test and run record.** The thermal-beam test uses the same geometry code as the full model, so names and sizes cannot drift apart. Every run writes `run_metadata.json` with the mode, number of events, Geant4 version, physics list and input files.

**Listing —** `prod/geant4_ambe/src/main.cc`

```{runcode} text
:file: mc/code/prod/geant4_ambe/src/main.cc
:norun:
```
