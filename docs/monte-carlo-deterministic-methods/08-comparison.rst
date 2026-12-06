Chapter 8 — Deterministic versus Monte Carlo: Which Is Better, and Why?
=======================================================================

   **In simple words.** Which method is better? Neither in general.
   Deterministic methods are fast and noise-free when the problem is
   small or smooth enough to chop into pieces; Monte Carlo is the method
   of choice when the geometry or the physics is too complicated to chop
   up faithfully. The best modern tools use both together.

8.1 The question is badly posed — until the problem is specified
----------------------------------------------------------------

Both families solve the same equation (0.1) and need the same nuclear
data. They differ in *what they approximate* and therefore in *how their
errors behave*. The evidence of Chapters 1 and 2 allows a quantitative
answer.

8.2 Accuracy: two kinds of error
--------------------------------

+----------------+------------------------------------------------+-----------------------------------+
|                | **Deterministic (**\ :math:`S_{N}`\ **,        | **Monte Carlo**                   |
|                | diffusion, CP)**                               |                                   |
+================+================================================+===================================+
| Error type     | systematic: truncation in angle, space, energy | statistical:                      |
|                |                                                | :math:`\sigma \propto N^{- 1/2}`; |
|                |                                                | no truncation in angle, space or  |
|                |                                                | energy (continuous-energy codes)  |
+----------------+------------------------------------------------+-----------------------------------+
| Convergence    | :math:`O\left( h^{p} \right)`,                 | :math:`N^{- 0.493}` measured,     |
|                | :math:`O\left( N^{- q} \right)`: we measured   | :math:`N^{- 1/2}` theory, in      |
|                | :math:`p = 2.00` (diamond difference), angular | *any* dimension                   |
|                | :math:`N^{- 2.1}` (Gauss–Legendre) or much     |                                   |
|                | faster (double-Gauss)                          |                                   |
+----------------+------------------------------------------------+-----------------------------------+
| Error estimate | requires mesh / quadrature refinement          | comes free with every tally, *if* |
|                | (Richardson)                                   | histories are independent         |
|                |                                                | (Pitfall 2 of Ch. 1 shows when it |
|                |                                                | is not)                           |
+----------------+------------------------------------------------+-----------------------------------+
| Characteristic | ray effects, negative fluxes, model error      | undersampling of rare events,     |
| failure        | (diffusion: 5–11% in :math:`k` for our small   | unconverged source,               |
|                | systems)                                       | under-estimated σ                 |
+----------------+------------------------------------------------+-----------------------------------+
| What you get   | the whole                                      | only the quantities tallied       |
|                | :math:`\psi\left( \mathbf{r},\Omega,E \right)` |                                   |
+----------------+------------------------------------------------+-----------------------------------+

A deterministic result is *biased but noiseless*; a Monte Carlo result
is *unbiased but noisy*. The deterministic bias can be made as small as
desired by refinement, but it is easy to forget to check; the Monte
Carlo noise can be made as small as desired by more histories, but local
tallies converge far more slowly than global ones.

8.3 Cost: a measured comparison
-------------------------------

For Ua-1-0-SL (one group, one dimension) we measured wall-clock time
against the error in :math:`k` for the Fortran codes (process start-up
included):

+--------------------+-------------------------+-------------------------------+--------+
| **Method**         | **settings**            | **error in** :math:`k`        | **time |
|                    |                         |                               | (s)**  |
+====================+=========================+===============================+========+
| Monte Carlo        | :math:`N = 1000` × 200  | :math:`2.2 \times 10^{- 3}`   | 0.031  |
|                    | active                  | (1σ)                          |        |
+--------------------+-------------------------+-------------------------------+--------+
| Monte Carlo        | :math:`N = 64\, 000` ×  | :math:`3.3 \times 10^{- 4}`   | 1.76   |
|                    | 200 active              | (1σ)                          |        |
+--------------------+-------------------------+-------------------------------+--------+
| :math:`S_{8}`-DG,  |                         | .. math:: 8.0 \times 10^{- 5} | 0.003  |
| 40 cells           |                         |                               |        |
+--------------------+-------------------------+-------------------------------+--------+
| :math:`S_{16}`-DG, |                         | .. math:: 1.9 \times 10^{- 7} | 0.033  |
| 320 cells          |                         |                               |        |
+--------------------+-------------------------+-------------------------------+--------+
| :math:`S_{32}`-DG, |                         | .. math:: 5 \times 10^{- 8}   | 0.13   |
| 640 cells          |                         |                               |        |
+--------------------+-------------------------+-------------------------------+--------+

.. figure:: media/image39.png
   :width: 3.61667in

   Cost against accuracy for the one-group slab: the deterministic    method is several orders of magnitude cheaper in 1-D.

To match the :math:`S_{16}` accuracy of :math:`2 \times 10^{- 7}` Monte
Carlo would need
:math:`\left( 3.3 \times 10^{- 4}/2 \times 10^{- 7} \right)^{2} \approx 3 \times 10^{6}`
times more histories — about two months on one core. **In one dimension,
with one group, deterministic methods win by six or more orders of
magnitude.**

Why does the picture reverse in real reactor and shielding problems?
Count unknowns. A 3-D :math:`S_{N}` calculation with :math:`10^{7}`
cells, 300 groups and :math:`S_{16}` (288 directions) carries
:math:`\sim 10^{12}` angular-flux unknowns, plus memory and meshing of
every pin and detector; the deterministic cost grows with the *size of
phase space*, whatever the question. The Monte Carlo cost depends on the
*question*: an integral quantity such as :math:`k_{eff}` to
:math:`10^{- 4}` needs :math:`\sim 10^{8}` histories regardless of
geometric detail, in continuous energy and exact geometry. The
cross-over in favour of Monte Carlo occurs when geometric complexity,
continuous-energy physics or the need to avoid any discretisation
dominates — which is the case for most criticality-safety and many
detector problems.

8.4 Where each wins
-------------------

+-------------------------+----------------------------+---------------------------+
| **Situation**           | **Preferred**              | **Reason (evidence in     |
|                         |                            | these notes)**            |
+=========================+============================+===========================+
| 1-D/2-D lattice cells,  | deterministic (CP, MOC,    | noiseless, fast, whole    |
| many cases, sensitivity | :math:`S_{N}`)             | solution; Table 2.3,      |
| studies                 |                            | Section 8.3               |
+-------------------------+----------------------------+---------------------------+
| Full-core design with   | deterministic (nodal       | speed; small statistical  |
| feedback and depletion  | diffusion) with            | noise would corrupt       |
|                         | lattice-code cross         | feedback                  |
|                         | sections                   |                           |
+-------------------------+----------------------------+---------------------------+
| Criticality safety,     | Monte Carlo                | exact geometry,           |
| benchmark analysis      |                            | continuous energy;        |
| (Godiva)                |                            | Chapter 7                 |
+-------------------------+----------------------------+---------------------------+
| Small systems, voids,   | Monte Carlo or high-order  | diffusion 5–11% low/high  |
| streaming, strong       | transport — **not          | in :math:`k` (Table 2.3), |
| absorbers               | diffusion**                | Table 2.1                 |
+-------------------------+----------------------------+---------------------------+
| Localised sources in    | Monte Carlo (or            | ray effects (Pitfall 3 of |
| weakly scattering media | :math:`S_{N}` with         | Ch. 2)                    |
|                         | first-collision source)    |                           |
+-------------------------+----------------------------+---------------------------+
| Deep penetration,       | **hybrid** (deterministic  | analog FOM falls by       |
| detectors far behind    | adjoint + Monte Carlo)     | :math:`> 10^{3}` between  |
| shields                 |                            | 2 and 10 mfp (Table 1.3)  |
+-------------------------+----------------------------+---------------------------+
| Whole-field quantities  | deterministic              | MC gives only what is     |
| (flux maps, adjoints,   |                            | tallied                   |
| perturbations)          |                            |                           |
+-------------------------+----------------------------+---------------------------+
| Quantum ground states   | deterministic              | FD/Numerov reach          |
| (hydrogen: 1 dimension  |                            | :math:`10^{- 10}` in      |
| after separation)       |                            | milliseconds              |
+-------------------------+----------------------------+---------------------------+
| Quantum many-body       | Monte Carlo (VMC, DMC)     | the dimension             |
| ground states           |                            | :math:`3N_{e}` makes      |
|                         |                            | grids impossible; error   |
|                         |                            | :math:`\propto N^{- 1/2}` |
|                         |                            | in any dimension          |
+-------------------------+----------------------------+---------------------------+
| Resonance               | deterministic tables       | both exact methods agree  |
| self-shielding, many    | (Bondarenko, NR/WR) for    | within 1.2σ, NR fails by  |
| temperatures and        | production; Monte Carlo or | 10% at low dilution       |
| dilutions               | fine-group slowing down    | (Table 4.1)               |
|                         | for reference              |                           |
+-------------------------+----------------------------+---------------------------+
| Within-group problems   | deterministic with DSA or  | SI 9005 sweeps, GMRES     |
| with                    | Krylov acceleration        | 414, DSA 10 (Table 5.2)   |
| :math:`c \rightarrow 1` |                            |                           |
+-------------------------+----------------------------+---------------------------+
| Large, loosely coupled  | either, but accelerated:   | 585 → 28 outer iterations |
| cores (DR → 1)          | Wielandt / CMFD            | (Table 5.1); MC local     |
|                         |                            | error bars 7.8× too small |
|                         |                            | (Ch. 1)                   |
+-------------------------+----------------------------+---------------------------+

**The two families compute the same mathematics.** Chapter 3 showed it
most directly: Monte Carlo sampled the Neumann series of collisions term
by term, the collision-probability recurrence summed the same terms, and
both agreed with the :math:`S_{N}` transmission to six digits. Chapter 4
did the same for resonance absorption: analog Monte Carlo and the
deterministic slowing-down recurrence agree to within statistics in all
eighteen cases. The differences between the families are therefore not
in *what* they compute but in *how the error behaves* — discretisation
(Chapter 6, Table 6.3) against statistics (Table 6.2).

8.5 Hybrid methods: the modern answer
-------------------------------------

The two families are complementary, and the most powerful production
schemes combine them.

- **CADIS / FW-CADIS** [13]: a coarse deterministic *adjoint* solution
  :math:`\phi^{\dagger}` gives the importance of every region of phase
  space to the detector. The Monte Carlo source is biased in proportion
  to :math:`\phi^{\dagger}q` and weight windows are set to
  :math:`\propto 1/\phi^{\dagger}`. In the zero-variance limit every
  particle contributes the same score (compare the zero-variance
  property of VMC, Eq. 1.8). Our MAVRIC input for Problem A is exactly
  this scheme.
- **Acceleration of Monte Carlo criticality calculations** with
  coarse-mesh deterministic (CMFD) solutions to converge the fission
  source faster — the cure for Pitfall 1 of Chapter 1.
- **Deterministic codes with Monte Carlo cross sections**: lattice
  calculations by Monte Carlo provide homogenised group constants for
  nodal diffusion.

8.6 Verdict
-----------

Neither method is “better”. Deterministic methods are better when phase
space is small or smooth enough to mesh, when the whole solution or many
solutions are needed, and when noise is unacceptable; Monte Carlo is
better when the geometry or the energy dependence is too complex to
discretise faithfully, when a few integral answers are wanted, and when
the dimension is high. The decisive practical advantage of Monte Carlo
is that it has **no discretisation error to verify** — its remaining
errors (statistics, source convergence, data) are diagnosable with the
tools of Chapter 1. The decisive advantage of deterministic methods is
**efficiency and completeness** — at the price of discretisation errors
that must be measured by refinement, as in Chapter 2. A well-trained
analyst uses each to check the other: the same Godiva sphere by KENO-VI
and XSDRNPM, the same slab by Monte Carlo and :math:`S_{N}` (Tables 1.1
and 2.3) — and, for the hardest problems, uses them together.

References for Chapter 8
------------------------

[1] Lewis & Miller (1984), Chs. 3, 7. [2] Kalos & Whitlock (2008), Ch.
6, Sec. 8.1. [8] Adams & Larsen (2002). [11] Brown (2006). [13] Wagner &
Haghighat (1998).