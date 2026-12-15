# The staged workflow in SCALE and in Geant4

The SCALE chain separates *where the neutrons come from* from *how they reach the detector*. Geant4 has no criticality solver, so the analogue is architectural, not literal:

| SCALE stage | role | Geant4 analogue in this project |
|---|---|---|
| CSAS6 / KENO-VI | $k$-eigenvalue calculation; fission source collected on `read grid 1` (`cds=yes`) | **Stage A** (`--mode stageA`): Am–Be source and lead capsule only; every particle leaving the outer capsule surface is recorded and killed |
| MT2MSM | converts the KENO fission-source map into a mesh source file (`.msm`) | **phase-space file**: particle, energy, position, direction, time, weight, event and track IDs, creator process; side-car `.meta.json` with the number of source histories |
| MAVRIC / Monaco | fixed-source transport with `noFissions`, region tally in the air sphere | **Stage B** (`--mode stageB`): detectors only; the phase space is replayed, one Geant4 event per Stage A source event |

The hand-off is exact only if the file keeps **everything** the downstream transport needs: an energy histogram alone would lose the position–direction correlation of the leaking particles, and replaying one record per event would break the correlation between particles that left the capsule together. The normalisation is per *source* history of the first stage (KENO: per fission neutron; Stage A: per Am–Be neutron), never per record of the second stage.

**When not to stage.** For a compact problem in which source and detectors sit in one geometry, a single run (`--mode full`) is simpler and has no hand-off error. Staging pays when the source stage is expensive or one source is reused for many detector or shielding configurations — and it neglects particles that leave the capsule, scatter in the detectors and come back into the capsule (here a negligible effect: the detectors subtend about $10^{- 3}$ of the solid angle each).
