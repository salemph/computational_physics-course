# Chapter 8 — Deterministic versus Monte Carlo: Which Is Better, and Why?

> **In simple words.** Which method is better? Neither in general. Deterministic methods are fast and noise-free when the problem is small or smooth enough to chop into pieces; Monte Carlo is the method of choice when the geometry or the physics is too complicated to chop up faithfully. The best modern tools use both together.

## 8.1 The question is badly posed — until the problem is specified

Both families solve the same equation (0.1) and need the same nuclear data. They differ in *what they approximate* and therefore in *how their errors behave*. The evidence of Chapters 1 and 2 allows a quantitative answer.

## 8.2 Accuracy: two kinds of error

|  | **Deterministic (**$`S_{N}`$**, diffusion, CP)** | **Monte Carlo** |
|----|----|----|
| Error type | systematic: truncation in angle, space, energy | statistical: $`\sigma \propto N^{- 1/2}`$; no truncation in angle, space or energy (continuous-energy codes) |
| Convergence | $`O\left( h^{p} \right)`$, $`O\left( N^{- q} \right)`$: we measured $`p = 2.00`$ (diamond difference), angular $`N^{- 2.1}`$ (Gauss–Legendre) or much faster (double-Gauss) | $`N^{- 0.493}`$ measured, $`N^{- 1/2}`$ theory, in *any* dimension |
| Error estimate | requires mesh / quadrature refinement (Richardson) | comes free with every tally, *if* histories are independent (Pitfall 2 of Ch. 1 shows when it is not) |
| Characteristic failure | ray effects, negative fluxes, model error (diffusion: 5–11% in $`k`$ for our small systems) | undersampling of rare events, unconverged source, under-estimated σ |
| What you get | the whole $`\psi\left( \mathbf{r},\Omega,E \right)`$ | only the quantities tallied |

A deterministic result is *biased but noiseless*; a Monte Carlo result is *unbiased but noisy*. The deterministic bias can be made as small as desired by refinement, but it is easy to forget to check; the Monte Carlo noise can be made as small as desired by more histories, but local tallies converge far more slowly than global ones.

## 8.3 Cost: a measured comparison

For Ua-1-0-SL (one group, one dimension) we measured wall-clock time against the error in $`k`$ for the Fortran codes (process start-up included):

| **Method** | **settings** | **error in** $`k`$ | **time (s)** |
|----|----|----|----|
| Monte Carlo | $`N = 1000`$ × 200 active | $`2.2 \times 10^{- 3}`$ (1σ) | 0.031 |
| Monte Carlo | $`N = 64\, 000`$ × 200 active | $`3.3 \times 10^{- 4}`$ (1σ) | 1.76 |
| $`S_{8}`$-DG, 40 cells |  | 
$$
8.0 \times 10^{- 5}
$$ | 0.003 |
| $`S_{16}`$-DG, 320 cells |  | 
$$
1.9 \times 10^{- 7}
$$ | 0.033 |
| $`S_{32}`$-DG, 640 cells |  | 
$$
5 \times 10^{- 8}
$$ | 0.13 |

<figure>
<img src="docs/monte-carlo-deterministic-methods/media/media/image39.png" style="width:3.61667in;height:2.55386in" alt="Cost against accuracy for the one-group slab: the deterministic method is several orders of magnitude cheaper in 1-D." />
<figcaption aria-hidden="true"><p>Cost against accuracy for the one-group slab: the deterministic method is several orders of magnitude cheaper in 1-D.</p></figcaption>
</figure>

To match the $`S_{16}`$ accuracy of $`2 \times 10^{- 7}`$ Monte Carlo would need $`\left( 3.3 \times 10^{- 4}/2 \times 10^{- 7} \right)^{2} \approx 3 \times 10^{6}`$ times more histories — about two months on one core. **In one dimension, with one group, deterministic methods win by six or more orders of magnitude.**

Why does the picture reverse in real reactor and shielding problems? Count unknowns. A 3-D $`S_{N}`$ calculation with $`10^{7}`$ cells, 300 groups and $`S_{16}`$ (288 directions) carries $`\sim 10^{12}`$ angular-flux unknowns, plus memory and meshing of every pin and detector; the deterministic cost grows with the *size of phase space*, whatever the question. The Monte Carlo cost depends on the *question*: an integral quantity such as $`k_{eff}`$ to $`10^{- 4}`$ needs $`\sim 10^{8}`$ histories regardless of geometric detail, in continuous energy and exact geometry. The cross-over in favour of Monte Carlo occurs when geometric complexity, continuous-energy physics or the need to avoid any discretisation dominates — which is the case for most criticality-safety and many detector problems.

## 8.4 Where each wins

| **Situation** | **Preferred** | **Reason (evidence in these notes)** |
|----|----|----|
| 1-D/2-D lattice cells, many cases, sensitivity studies | deterministic (CP, MOC, $`S_{N}`$) | noiseless, fast, whole solution; Table 2.3, Section 8.3 |
| Full-core design with feedback and depletion | deterministic (nodal diffusion) with lattice-code cross sections | speed; small statistical noise would corrupt feedback |
| Criticality safety, benchmark analysis (Godiva) | Monte Carlo | exact geometry, continuous energy; Chapter 7 |
| Small systems, voids, streaming, strong absorbers | Monte Carlo or high-order transport — **not diffusion** | diffusion 5–11% low/high in $`k`$ (Table 2.3), Table 2.1 |
| Localised sources in weakly scattering media | Monte Carlo (or $`S_{N}`$ with first-collision source) | ray effects (Pitfall 3 of Ch. 2) |
| Deep penetration, detectors far behind shields | **hybrid** (deterministic adjoint + Monte Carlo) | analog FOM falls by $`> 10^{3}`$ between 2 and 10 mfp (Table 1.3) |
| Whole-field quantities (flux maps, adjoints, perturbations) | deterministic | MC gives only what is tallied |
| Quantum ground states (hydrogen: 1 dimension after separation) | deterministic | FD/Numerov reach $`10^{- 10}`$ in milliseconds |
| Quantum many-body ground states | Monte Carlo (VMC, DMC) | the dimension $`3N_{e}`$ makes grids impossible; error $`\propto N^{- 1/2}`$ in any dimension |
| Resonance self-shielding, many temperatures and dilutions | deterministic tables (Bondarenko, NR/WR) for production; Monte Carlo or fine-group slowing down for reference | both exact methods agree within 1.2σ, NR fails by 10% at low dilution (Table 4.1) |
| Within-group problems with $`c \rightarrow 1`$ | deterministic with DSA or Krylov acceleration | SI 9005 sweeps, GMRES 414, DSA 10 (Table 5.2) |
| Large, loosely coupled cores (DR → 1) | either, but accelerated: Wielandt / CMFD | 585 → 28 outer iterations (Table 5.1); MC local error bars 7.8× too small (Ch. 1) |

**The two families compute the same mathematics.** Chapter 3 showed it most directly: Monte Carlo sampled the Neumann series of collisions term by term, the collision-probability recurrence summed the same terms, and both agreed with the $`S_{N}`$ transmission to six digits. Chapter 4 did the same for resonance absorption: analog Monte Carlo and the deterministic slowing-down recurrence agree to within statistics in all eighteen cases. The differences between the families are therefore not in *what* they compute but in *how the error behaves* — discretisation (Chapter 6, Table 6.3) against statistics (Table 6.2).

## 8.5 Hybrid methods: the modern answer

The two families are complementary, and the most powerful production schemes combine them.

- **CADIS / FW-CADIS** \[13\]: a coarse deterministic *adjoint* solution $`\phi^{\dagger}`$ gives the importance of every region of phase space to the detector. The Monte Carlo source is biased in proportion to $`\phi^{\dagger}q`$ and weight windows are set to $`\propto 1/\phi^{\dagger}`$. In the zero-variance limit every particle contributes the same score (compare the zero-variance property of VMC, Eq. 1.8). Our MAVRIC input for Problem A is exactly this scheme.
- **Acceleration of Monte Carlo criticality calculations** with coarse-mesh deterministic (CMFD) solutions to converge the fission source faster — the cure for Pitfall 1 of Chapter 1.
- **Deterministic codes with Monte Carlo cross sections**: lattice calculations by Monte Carlo provide homogenised group constants for nodal diffusion.

## 8.6 Verdict

Neither method is “better”. Deterministic methods are better when phase space is small or smooth enough to mesh, when the whole solution or many solutions are needed, and when noise is unacceptable; Monte Carlo is better when the geometry or the energy dependence is too complex to discretise faithfully, when a few integral answers are wanted, and when the dimension is high. The decisive practical advantage of Monte Carlo is that it has **no discretisation error to verify** — its remaining errors (statistics, source convergence, data) are diagnosable with the tools of Chapter 1. The decisive advantage of deterministic methods is **efficiency and completeness** — at the price of discretisation errors that must be measured by refinement, as in Chapter 2. A well-trained analyst uses each to check the other: the same Godiva sphere by KENO-VI and XSDRNPM, the same slab by Monte Carlo and $`S_{N}`$ (Tables 1.1 and 2.3) — and, for the hardest problems, uses them together.

## References for Chapter 8

\[1\] Lewis & Miller (1984), Chs. 3, 7. \[2\] Kalos & Whitlock (2008), Ch. 6, Sec. 8.1. \[8\] Adams & Larsen (2002). \[11\] Brown (2006). \[13\] Wagner & Haghighat (1998).
