# Corrections to the application

1.  **Spectrum reader (blocking).** The file has four comment lines and a header. The original reader skipped one line, then `std::stod("energy_MeV")` threw `std::invalid_argument`; `main()` caught it and stopped before the first event. The new reader skips blank, `#` and non-numeric lines, requires strictly increasing energies and non-negative weights, and prints the number of bins and the mean energy.
2.  **Spectrum sampling.** The table was sampled as 43 delta functions. It is now a histogram: bin edges half-way between the centres, the bin chosen from the cumulative distribution (`std::upper_bound`, so zero-weight bins are never chosen) and the energy uniform inside the bin.
3.  **He-3 density.** Computed from $\rho = PM/(RT)$ at the declared 4 atm and 293.15 K.
4.  **Scoring.** Per event and detector: neutron, gamma and other boundary entries; **unique tracks** (a track that leaves and re-enters counts once); **He-3(n,p)T captures** (a neutron step in a He-3 volume whose secondaries include a proton and a triton; incident energy, position and process written to `he3_captures.csv`); deposited energy in total and split into heavy charged particles (p, t, ions), e⁻/e⁺ and other. Crossing records carry the track ID, the entry (post-step) energy and the weight.
5.  **Modes and metadata.** One geometry code for the four modes, so volume names and dimensions cannot drift; `run_metadata.json` records the mode, number of events, Geant4 version, physics list and inputs.

**Listing —** `prod/geant4_ambe/src/main.cc`

```{runcode} text
:file: mc/code/prod/geant4_ambe/src/main.cc
:norun:
```
