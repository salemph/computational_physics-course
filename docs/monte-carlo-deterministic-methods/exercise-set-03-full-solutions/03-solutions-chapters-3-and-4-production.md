# Solutions, Chapters 3 and 4 — production codes and comparison

**S3.1 — Commands.**

    (a) mkdir build && cd build && cmake .. && make -j4 && ./nsrc runA.mac
    (b) mcnp6 i=deck tasks 8       mcnp6 ip i=deck        mcnp6 c runtpe=runtpe
    (c) conda create -n openmc-env -c conda-forge openmc ; conda activate openmc-env
        export OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml
    (d) scalerte godiva_csas6.inp          (output: godiva_csas6.out)

**S3.2 — One Geant4 event.** `/run/beamOn N` starts the run (`RunAction::BeginOfRunAction`). Event $i$: `GeneratePrimaries` creates a neutron at the origin with a Watt energy and an isotropic direction, and puts it on the stack as a track. Each step, the elastic, inelastic, capture and fission processes propose distances; the shortest wins, or the volume boundary does. The neutron moves, the winning process acts, and any secondaries (gammas, protons) go on the stack. After every step, `SteppingAction::UserSteppingAction` runs: **this is where we score** — if the step lies in a He-3 sphere, its length is added to that detector’s track-length sum. The track ends when the neutron is captured or leaves the world; the event ends when the stack is empty. `EndOfRunAction` divides by $V_{i}N$ and writes the CSV file.

**S3.3 — Symmetry test.** Godiva is a sphere in vacuum with a spherically symmetric fission source, so the flux depends only on $R$: the five angles must agree within statistics. A significant difference means an error in geometry, source or tally — a free check. Problem A is not symmetric: lead covers $+ x$ (θ = 0°), and the cube corners give 45° and 135° longer hydrogen paths.

**S3.4 — Not** $k_{eff}$**.** By Eq. (1.5) the first generation from an assumed source gives $k_{1} = \sum_{n}^{}a_{n}k_{n}/\sum a_{n}$, a mixture of modes weighted by how the start source projects on them. Only after the higher modes decay is the ratio $k_{0}$. To obtain $k_{eff}$: bank the fission sites of each generation, use them as the next source, discard the first generations (until the entropy is flat), and average the rest — or use MCNP `KCODE`, OpenMC or KENO.

**S3.5 — Units.** OpenMC works in eV, so $a = 1.025$ is read as 1.025 eV instead of $1.025 \times 10^{6}$ eV. The source is born almost thermal. The input is valid, so the code runs and gives plausible-looking but wrong detector responses. Always plot the source spectrum and compare its mean with $3a/2 + a^{2}b/4 = 2.31$ MeV.

**S4.1 — Spent-fuel cask.** Deterministic $S_{N}$ would need a fine 3-D mesh of 32 assemblies and the steel, with hundreds of groups and directions ($> 10^{11}$ unknowns), and would show ray effects towards a small detector. Analog Monte Carlo has the geometry right, but the detector is behind about 15 mean free paths, so its FOM is hopeless (the deep-penetration cost of E1.2: $N$ grows like $e^{T}$). The answer is **hybrid**: a coarse deterministic adjoint for the detector builds the importance map (CADIS), then Monte Carlo runs with weight windows — SCALE/MAVRIC, or MCNP with ADVANTG weight windows.
