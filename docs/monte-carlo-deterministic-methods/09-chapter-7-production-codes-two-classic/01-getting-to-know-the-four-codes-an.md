# 7.0 Getting to know the four codes — an introduction for beginners

**In simple words.** All four programs do what our small Monte Carlo codes of Chapter 1 do: follow neutrons one by one, from birth to death, and count what we ask them to count. What changes is the scale: real 3-D geometry, real materials, continuous-energy nuclear data for hundreds of nuclides, and tested statistics. Each program has a different way of *describing* the problem to it:

|                 | **Geant4**                                     | **MCNP6**                          | **OpenMC**                                 | **SCALE**                                                 |
|---------------|---------------|---------------|---------------|---------------|
| What it is      | C++ **toolkit**: you write a program           | ready program, text **input deck** | ready program, **Python** builds the input | **package** of sequences (MC and deterministic)           |
| Main use        | detectors, medical, space, high-energy physics | criticality, shielding, detectors  | reactor physics, criticality, depletion    | criticality safety, shielding, reactor physics, licensing |
| Licence         | free, open source                              | export-controlled (RSICC)          | free, open source                          | export-controlled (RSICC / ORNL)                          |
| Nuclear data    | G4NDL (from evaluated files)                   | ACE tables (`.80c` …)              | HDF5 libraries                             | AMPX libraries (CE and multigroup)                        |
| $k$-eigenvalue  | no (fixed source only)                         | yes (`KCODE`)                      | yes (`eigenvalue` mode)                    | yes (CSAS / KENO, Shift)                                  |
| You run it with | `./myapp run.mac`                              | `mcnp6 i=input`                    | `openmc` or `model.run()`                  | `scalerte input.inp` or Fulcrum                           |

## 7.0.1 Geant4

**What it is.** Geant4 is a C++ library, not a ready-made program \[15\], \[25\]. You write a small application: you describe the geometry and materials, choose a physics list, define the source, and decide what to score. The toolkit does all the transport. Geant4 does not provide default behaviour for the mandatory user classes; the run manager checks that they exist when the run is initialised and started \[25\].

**How to install and build.** Install Geant4 (version 11 or later) with its data sets, including the neutron data G4NDL (CMake option `GEANT4_INSTALL_DATA=ON`), then build your application with CMake:

```bash
mkdir build && cd build
cmake ..            # finds Geant4 through Geant4Config.cmake
make -j4
./nsrc runA.mac     # run with a macro file
```

**The main classes (what you write).**

| **Class**                                            | **Mandatory?** | **What it does**                                                                   | **In our application (Section 7.4)**       |
|------------------|------------------|------------------|------------------|
| `main()`                                             | yes            | creates `G4RunManager`, registers the classes below, executes the macro            | `nsrc.cc`                                  |
| `G4VUserDetectorConstruction::Construct()`           | yes            | materials, solids (`G4Box`, `G4Orb`…), logical and physical volumes                | PE block, Pb slab, 15 He-3 spheres; Godiva |
| Physics list (e.g. `QGSP_BIC_HP`)                    | yes            | which particles and interactions; `_HP` = high-precision neutron data below 20 MeV | `QGSP_BIC_HP` + `G4ThermalNeutrons`        |
| `G4VUserActionInitialization::Build()`               | yes            | creates the user actions                                                           | `ActionInitialization`                     |
| `G4VUserPrimaryGeneratorAction::GeneratePrimaries()` | yes            | the source: one primary particle per event                                         | isotropic Watt neutron                     |
| `G4UserRunAction`                                    | optional       | begin/end of run: open files, normalise, write results                             | writes `nsrc_problemA.csv`                 |
| `G4UserEventAction`, `G4UserTrackingAction`          | optional       | begin/end of each event or track                                                   | —                                          |
| `G4UserSteppingAction::UserSteppingAction()`         | optional       | called after **every step**: the place for custom scoring                          | track length in detectors, He-3 reactions  |

**How Geant4 processes a calculation.** The vocabulary is *run → event → track → step* \[25\]. A **run** (`/run/beamOn N`) contains $N$ **events**; an event starts with the primary particle(s) from your generator; every particle (primary or secondary) is a **track** taken from a stack; each track advances in **steps**. At each step, every physics process that applies to the particle proposes a distance to its next interaction — sampled from its cross section exactly as in Eq. (1.3) — and the shortest proposal, or the distance to the next volume boundary, wins. The particle moves, the winning process acts (elastic scatter, capture, fission…), secondaries are pushed on the stack, and your stepping action is called. When the stack is empty the event ends; when all events are done, your run action writes the results.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId195.png
:alt: How Geant4 processes a calculation: run, event, track and step, with the user hooks.
:width: 80%
:align: center

How Geant4 processes a calculation: run, event, track and step, with the user hooks.
```

**Typical commands in a macro.** `/run/initialize` (build geometry and physics), `/run/beamOn 1000000` (start), `/random/setSeeds 1 2` (reproducibility), `/vis/open` … (visualisation), `/control/execute file.mac`. Our application adds `/nsrc/problem A|B`.

**What Geant4 does not do.** It has no built-in $k$-eigenvalue iteration and no automatic tally statistics: the user computes means and errors (our `RunAction`). That is why Godiva’s $k_{eff}$ is computed with MCNP, OpenMC or KENO.

## 7.0.2 MCNP6

**What it is.** MCNP (Monte Carlo N-Particle, Los Alamos) is a general-purpose, continuous-energy, generalised-geometry transport code for neutrons, photons, electrons and many other particles \[18\]. It is distributed by RSICC under export control.

**How to use it.** You write one text file, the *input deck*: a title line; **cell cards** (each cell = material, density, a region bounded by surfaces, importance); a blank line; **surface cards** (planes, spheres, macrobodies such as `RPP`); a blank line; **data cards** (`MODE`, materials `M`, thermal tables `MT`, source `SDEF` or `KCODE`, tallies `F1…F8`, `NPS`). Section 7.3 explains every card of our two decks.

**How to run it.**

```bash
mcnp6 i=cf252_shield.i              # serial
mcnp6 i=cf252_shield.i tasks 8      # 8 OpenMP threads
mpirun -np 64 mcnp6.mpi i=godiva.i  # MPI on a cluster
mcnp6 ip i=godiva.i                 # plot the geometry before running
mcnp6 c runtpe=runtpe               # continue an interrupted run
```

The run produces an output file `outp` and a continue-run file `runtpe` (plus `mctal` for tallies in machine-readable form and `meshtal` for mesh tallies) \[18\].

**How MCNP processes a calculation.** After reading and checking the input and loading the ACE data tables listed in `xsdir`, MCNP runs *histories*: sample a source particle; sample the distance to collision and compare it with the distance to the next surface; at a surface, enter the next cell (applying importance splitting or roulette); at a collision, choose the nuclide, the reaction and the outgoing energy and direction; score tallies; continue until the particle is absorbed, escapes or is killed. In a `KCODE` run the histories are grouped into cycles exactly as in our `mc_keff` (Chapter 1): fission sites of one cycle are the source of the next, inactive cycles are skipped, and $k$ is averaged over the active ones.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId199.png
:alt: How MCNP processes a calculation.
:width: 80%
:align: center

How MCNP processes a calculation.
```

**How to read the output.** Check, in this order: (1) warnings and fatal errors at the top; (2) for `KCODE`, the Shannon entropy and the final $k_{eff}$ with its confidence intervals; (3) for each tally, the **ten statistical checks** (relative error, VOV, figure-of-merit stability, slope of the score tail — Chapter 6); only tallies that pass them should be reported.

## 7.0.3 OpenMC

**What it is.** OpenMC is an open-source Monte Carlo code for neutron and photon transport, developed at MIT and Argonne \[14\]. The core is C++; the user interface is a Python package (`openmc`) that builds the model, runs the code and reads the results.

**How to install it.** The simplest route is conda-forge \[26\]:

```bash
conda create --name openmc-env openmc
conda activate openmc-env
export OPENMC_CROSS_SECTIONS=/path/to/endfb-vii.1-hdf5/cross_sections.xml
```

OpenMC finds its nuclear data through a `cross_sections.xml` file named either in `settings.xml` or in the `OPENMC_CROSS_SECTIONS` environment variable \[26\]; forgetting it is the most common first error.

**The main Python objects.**

| **Object**                                                                                                              | **What it describes**                                                                       |
|------------------------------------|------------------------------------|
| `openmc.Material`                                                                                                       | nuclides/elements, density, $S(\alpha,\beta)$ tables                                        |
| `openmc.Sphere`, `openmc.Plane`, `openmc.model.RectangularParallelepiped` …                                             | surfaces; `-s` / `+s` give the inside / outside half-spaces                                 |
| `openmc.Cell`, `openmc.Universe`, `openmc.Geometry`                                                                     | regions filled with materials                                                               |
| `openmc.Settings`                                                                                                       | run mode (`'fixed source'` or `'eigenvalue'`), particles, batches, inactive batches, source |
| `openmc.IndependentSource` + `openmc.stats.*`                                                                           | where, in which direction, at what energy particles are born                                |
| `openmc.Tally` with filters (`CellFilter`, `EnergyFilter`, `MeshFilter`) and scores (`'flux'`, `'(n,p)'`, `'fission'`…) | what to count                                                                               |
| `openmc.Model`                                                                                                          | bundles everything; `export_to_model_xml()`, `run()`                                        |
| `openmc.StatePoint`                                                                                                     | reads the results file                                                                      |

**How OpenMC processes a calculation.** The Python script writes XML; the `openmc` executable reads it, loads the HDF5 data, and loops over **batches** and, inside each batch, over **particles** (in parallel with threads and MPI). Each particle is transported exactly as in MCNP; tallies accumulate; at the end of a batch OpenMC updates $k$ and the Shannon entropy (eigenvalue mode) and the batch statistics of every tally. Results are written to `statepoint.N.h5` and read back in Python.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId203.png
:alt: How OpenMC processes a calculation.
:width: 80%
:align: center

How OpenMC processes a calculation.
```

**How to run our model.** `python3 build_models.py godiva --run` builds the model, runs OpenMC and prints the detector table (Section 7.2).

## 7.0.4 SCALE

**What it is.** SCALE (Oak Ridge National Laboratory) is a *suite* of verified and validated tools for criticality safety, reactor physics, radiation shielding, source-term characterisation and sensitivity/uncertainty analysis \[19\]. It contains **both** families of Chapter 8: Monte Carlo codes (KENO V.a, KENO-VI, Monaco, Shift) and deterministic codes (XSDRNPM 1-D $S_{N}$, Denovo 3-D $S_{N}$, Polaris lattice code).

**How it is organised.** You do not call a single code; you call a **sequence** — a chain of modules run in order. The first line of the input names it (`=csas6`, `=csas1`, `=mavric`, `=t-depl` …). Typical sequences used here:

| **Sequence** | **Modules called**                                 | **Method**                         | **Our input**            |
|------------------|------------------|------------------|------------------|
| CSAS6        | XSProc → KENO-VI                                   | Monte Carlo $k$ (CE or multigroup) | `godiva_csas6.inp`       |
| CSAS1        | XSProc → XSDRNPM                                   | 1-D deterministic $S_{N}$          | `godiva_csas1_xsdrn.inp` |
| MAVRIC       | XSProc → Denovo (adjoint $S_{N}$) → CADIS → Monaco | hybrid fixed source                | `cf252_mavric.inp`       |

**How to run it.** Every SCALE input is run with the runtime driver `scalerte`, which processes the input, finds each `=SEQUENCE` and calls the relevant modules; alternatively everything can be done from the Fulcrum graphical interface (input editing with auto-completion, running, output review, 3-D plots) \[19\], \[27\]:

```bash
scalerte godiva_csas6.inp              # creates godiva_csas6.out
scalerte -m -T /scratch/tmp file.inp   # keep temporary files in a chosen directory
```

**How SCALE processes a calculation.** `scalerte` starts the sequence. **XSProc** first turns the composition block into number densities and — for multigroup calculations — performs **resonance self-shielding**: the problem-dependent version of the Bondarenko and NR/WR treatment of Chapter 4. The transport module then runs (KENO-VI tracks neutrons generation by generation; XSDRNPM sweeps the $S_{N}$ equations; MAVRIC first solves an adjoint $S_{N}$ problem with Denovo to build importance maps, then runs Monaco). Results go to `input.out`, with additional data files for plotting in Fulcrum.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId207.png
:alt: How SCALE processes a calculation: the runtime driver, XSProc and the transport modules.
:width: 80%
:align: center

How SCALE processes a calculation: the runtime driver, XSProc and the transport modules.
```

## 7.0.5 Which code for which task — and how they relate to our small codes

| **Task**                      | **Our course code**                            | **Production code(s)**                                                           |
|------------------------|------------------------|------------------------|
| $k_{eff}$ of a bare system    | `mc_keff` (Ch. 1), `sn_slab`, `diff1d` (Ch. 2) | MCNP `KCODE`, OpenMC eigenvalue, SCALE CSAS6 (MC), CSAS1/XSDRNPM (deterministic) |
| Detector response to a source | `mc_fixed` (Ch. 1)                             | MCNP `SDEF` + F4/F5, OpenMC fixed source, Geant4, MAVRIC                         |
| Resonance self-shielding      | `resonance` (Ch. 4)                            | SCALE XSProc; MCNP/OpenMC treat it exactly in continuous energy                  |
| Deep penetration              | implicit capture (Ch. 1)                       | MCNP weight windows, MAVRIC CADIS                                                |
| Source convergence checks     | Shannon entropy in `mc_keff`                   | MCNP `HSRC`, OpenMC `entropy_mesh`, KENO                                         |

**Key points to remember.** (1) Geant4 is a toolkit you program; MCNP, OpenMC and SCALE are programs you feed an input. (2) All four sample random walks with exactly the algorithms of Chapter 1. (3) Always check the geometry by plotting it first, and check the statistical diagnostics before quoting a number. (4) Only MCNP, OpenMC and SCALE compute $k_{eff}$; SCALE additionally offers deterministic and hybrid methods in the same package.
