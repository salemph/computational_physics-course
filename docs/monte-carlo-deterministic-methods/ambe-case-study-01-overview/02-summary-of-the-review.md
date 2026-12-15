# Summary of the review

| item | finding | action |
|---|---|---|
| SCALE `detector.inp` | consistent: volumes, boundary, grid, start data, region numbering, `noFissions` checked; gallium of the benchmark entered as `cu` | comments added; Ga substitution flagged; no syntax change |
| SCALE `read biasing` | `windowRatio` alone has no effect without an importance map (analog run); analog is adequate here | documented |
| Geant4 spectrum reader | the file starts with four `#` lines and a header; the reader discarded one line and called `std::stod("energy_MeV")` → the program stopped before the first event | robust reader: comments, blanks and text lines skipped; energies must increase |
| Geant4 spectrum sampling | 43 discrete energies (delta functions) | histogram sampling inside each bin |
| He-3 density | 0.000537 g/cm³ is 4 atm at **0 °C**; the material was declared at 20 °C | ideal-gas density 0.000502 g/cm³ at 293.15 K |
| **He-3: 306 entries, 0 MeV** | not a scoring bug: bare He-3 is almost transparent to fast neutrons (≤ 0.17 expected interactions) | proven in "Why the He-3 volumes recorded zero energy"; `he3test` mode (thermal beam) added |
| scoring | entries, unique particles and energy deposit were mixed | separate tallies: entries, unique tracks, He-3(n,p)T captures, $E_{dep}$ split by heavy charged / e± / other |
| `PhaseSpaceWriter` | did not compile (`G4VProcess` incomplete); `event_id` always 0; recorded *entry into* the volume, not exit; could double count | rewritten: exit through the outer surface, real event ID, kill at surface, meta data |
| `PhaseSpacePrimaryGenerator` | one row per event (correlations lost) | rows grouped by `event_id`, weights kept, errors with line numbers |
| `run_simulation.py` | overwrote the hand-written `macros/run.mac` | macros generated in `build/`, logs and seeds kept, staged mode automated |
| `analyze_results.py`, `check_phase_space.py` | no schema checks, no uncertainties, no capture tally | schema checks, Poisson/standard errors per source history, surface/direction/grouping checks |
