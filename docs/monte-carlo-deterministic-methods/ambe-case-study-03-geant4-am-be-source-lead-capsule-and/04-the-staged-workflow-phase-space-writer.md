# The staged workflow: phase-space writer and replay

**Stage A** records a particle when a step ends on a geometry boundary, starts in the lead (`LeadCapsulePV`), and ends on the **outer** surface ($\rho = 3.0$ cm or $|z| = 5.5$ cm within 1 µm). The test on the surface matters: the cavity belongs to the mother volume, so a particle leaving the lead *inwards* also passes from the capsule to the world. The particle is then killed, so each outgoing particle is written once and the file is a true outward surface source. At the end of the run `phase_space.csv.meta.json` stores the number of source histories $N_{A}$.

**Stage B** reads the file and puts all rows with the same `event_id` into one Geant4 event, one primary vertex per row, with the recorded energy, position, direction, time and weight. It must be run with `/run/beamOn` equal to the number of events with records (the controller does this), and every tally is divided by $N_{A}$:
$$\text{tally per Am–Be neutron} = \frac{1}{N_{A}}\sum_{\text{Stage B events}} \text{score}.$$

**Validation of the hand-off.** Before Stage B is trusted, compare it with `--mode full` at equal $N_{A}$: entries, unique tracks and NaI deposition per source neutron must agree within the combined statistical errors. The only physics left out by staging is the return of particles from the detectors into the capsule.

**Listing —** `prod/geant4_ambe/include/PhaseSpaceWriter.hh`

```{runcode} text
:file: mc/code/prod/geant4_ambe/include/PhaseSpaceWriter.hh
:norun:
```

**Listing —** `prod/geant4_ambe/src/PhaseSpaceWriter.cc`

```{runcode} text
:file: mc/code/prod/geant4_ambe/src/PhaseSpaceWriter.cc
:norun:
```

**Listing —** `prod/geant4_ambe/include/PhaseSpacePrimaryGenerator.hh`

```{runcode} text
:file: mc/code/prod/geant4_ambe/include/PhaseSpacePrimaryGenerator.hh
:norun:
```

**Listing —** `prod/geant4_ambe/src/PhaseSpacePrimaryGenerator.cc`

```{runcode} text
:file: mc/code/prod/geant4_ambe/src/PhaseSpacePrimaryGenerator.cc
:norun:
```
