# Jezebel and an air detector: Geant4 version of the SCALE input detector.inp

The SCALE input runs three steps: KENO-VI finds k-eff and the fission source on a mesh,
MT2MSM turns that mesh into a source file, and MAVRIC transports the source to a sphere
of air 100 cm away with fission switched off. This project does the same in Geant4.

| SCALE | here |
|---|---|
| CSAS6 / KENO-VI, `read grid 1`, `cds=yes` | `jezebel --mode keff`: generation-by-generation fission-source iteration, k per generation, fission sites of the active generations on the same 12×12×12 mesh |
| MT2MSM | `python/mt2msm.py`: mesh tally to normalised mesh source and energy distribution |
| MAVRIC, mesh source, `mixture=1 allowResampling`, `noFissions`, `regionTally` | `jezebel --mode fixed`: samples the mesh source inside Jezebel only, kills fission neutrons, scores the track-length flux in the air sphere in batches |

Geometry and materials are taken from the input: Jezebel r = 6.38493 cm at the origin
(Pu-239 0.037047, Pu-240 0.0017512, Pu-241 0.00011674, Ga 0.0013752 atoms/b-cm), an air
sphere of the same size at x = 100 cm, void inside the boundary sphere r = 114 cm centred
at x = 57 cm. `--cu` uses copper instead of gallium, as the first version of the input did.

## Build and run

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
python3 python/run_jezebel.py                 # 250 generations of 20 000, 10 x 1e6 histories
python3 python/run_jezebel.py --npg 80000 --gen 1525 --nsk 25 --per-batch 10000000   # SCALE sizes
```

or step by step:

```bash
./build/jezebel macros/jezebel.mac --mode keff --npg 20000 --gen 250 --nsk 50
python3 python/mt2msm.py results/keff
./build/jezebel macros/jezebel.mac --mode fixed --msm results/keff --per-batch 1000000 --batches 10
python3 python/analyze_jezebel.py results/keff results/fixed
```

## What to expect

* k-eff close to the benchmark value 1.000 ± 0.002. Geant4 uses G4NDL continuous-energy
  data, SCALE here uses the 200-group v7-200n47g library, so a difference of a few
  tenths of a per cent is normal.
* Mean energy of the fission neutrons about 2.1 MeV; source centroid at the origin.
* About 10⁻³ of the leaking neutrons cross the air sphere; the flux there is close to
  (leakage per source neutron)/(4π·100²) because the sphere is far away and small.

## Differences from SCALE

* Both stages are analog: no implicit capture or weight windows in Geant4.
* KENO tallies the fission source with track-length weights; here each fission neutron
  born is one site. Both give the same distribution in the limit.
* Space and energy of the mesh source are separated (one fission spectrum for all cells),
  as in a standard MT2MSM conversion; for a bare fast sphere the spectrum hardly changes
  with position.
* `G4_AIR` stands for SCALE `dry-air`; the small density difference does not matter for
  the flux in such a thin sphere.
