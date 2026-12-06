Table of Contents
=================

How to use these notes
======================

These notes are written for PhD students who have met the Boltzmann
transport equation and the Schrödinger equation before, but who have not
yet *built* a transport solver and verified it. Part 0 is a short
refresher; the two main chapters then follow one fixed pattern so that
the two families of methods can be compared item by item:

+-----------------------------+-----------------------------+
| **Item**                    | **Content**                 |
+=============================+=============================+
| (a)                         | Theory and illustration,    |
|                             | with numbered citations [n] |
+-----------------------------+-----------------------------+
| (b)                         | Analytical scheme /         |
|                             | derivation                  |
+-----------------------------+-----------------------------+
| (c)                         | Numerical scheme: algorithm |
|                             | and logic flowchart         |
+-----------------------------+-----------------------------+
| (d)                         | Code in Python 3 **and**    |
|                             | Fortran 90 — both run and   |
|                             | cross-checked               |
+-----------------------------+-----------------------------+
| (e)                         | Verification:               |
|                             | normalisation, comparison   |
|                             | with exact / high-precision |
|                             | values                      |
+-----------------------------+-----------------------------+
| (f)                         | Normalisation,              |
|                             | orthogonality,              |
|                             | eigen-structure, generating |
|                             | functions, error analysis   |
|                             | and convergence theory,     |
|                             | with                        |
|                             | observed-versus-theoretical |
|                             | order plots                 |
+-----------------------------+-----------------------------+
| (g)                         | Known faults and pitfalls,  |
|                             | each with a demonstration   |
+-----------------------------+-----------------------------+
| (h)                         | Exercises (worked solutions |
|                             | in Appendix A)              |
+-----------------------------+-----------------------------+

Chapters 3–6 then treat four topics that cut across both families, again
with codes in both languages and the same (a)–(h) items: **recurrence
relations** (Chapter 3), **resonance absorption and self-shielding**
(Chapter 4), **recursive and iterative algorithms** — power iteration,
Wielandt shift, GMRES, Markov chains (Chapter 5) — and **convergence
theory** (Chapter 6). Chapter 7 models two classic problems — a **Cf-252
neutron source in a lead-shielded polyethylene block** and the **Godiva
bare HEU sphere** — in OpenMC, MCNP6, Geant4 and SCALE, with fifteen
detectors at five angles and three distances, and explains every card
and function. Chapter 8 compares the deterministic and Monte Carlo
families and answers the question *which is better, and when*.

**Reference values.** Every number quoted in Chapters 1, 2 and 4 was
produced by the codes listed in Appendix C and was obtained by running
both the Python and the Fortran version. The two Monte Carlo
implementations share a portable random-number generator and reproduce
each other *digit for digit*; the deterministic implementations agree to
all printed digits. Results of the licensed codes (MCNP, SCALE) and of
Geant4/OpenMC are **not** included: their inputs are provided for a
licensed user to run, together with the results the inputs should
reproduce (Section 7.6).

**Citations.** Numbered citations [n] refer to one master bibliography
(end of the notes); each chapter ends with the subset it cites, with
ISBN/DOI and section or equation numbers. Items that could not be
checked against a primary source are marked **[VERIFY]**.

**Notation.** :math:`\psi\left( \mathbf{r},\Omega,E \right)` angular
flux; :math:`\phi = \int_{4\pi}^{}\psi\, d\Omega` scalar flux;
:math:`\Sigma_{t},\Sigma_{s},\Sigma_{f},\Sigma_{c},\Sigma_{a}`
macroscopic total, scattering, fission, capture, absorption cross
sections (cm\ :math:`^{- 1}`); :math:`\nu` neutrons per fission;
:math:`c = \Sigma_{s}/\Sigma_{t}` scattering ratio; :math:`k`
multiplication eigenvalue; :math:`\mu = \cos\theta`; :math:`\xi` a
uniform random number on :math:`(0,1)`; atomic units
(:math:`\hslash = m_{e} = e = 1`, energies in hartree, lengths in bohr)
for hydrogen.

**One-group benchmark data** used throughout [7, Tables 5 and 11]:

+--------------+-------------+--------------------+--------------------+--------------------+--------------------+--------------------+
| **Material** | :math:`\nu` | :math:`\Sigma_{f}` | :math:`\Sigma_{c}` | :math:`\Sigma_{s}` | :math:`\Sigma_{t}` | :math:`k_{\infty}` |
+==============+=============+====================+====================+====================+====================+====================+
| PUb (Pu-239) | 2.84        | 0.081600           | 0.019584           | 0.225216           | 0.32640            | 2.2902             |
+--------------+-------------+--------------------+--------------------+--------------------+--------------------+--------------------+
| Ua (U-235)   | 2.70        | 0.065280           | 0.013056           | 0.248064           | 0.32640            | 2.2500             |
+--------------+-------------+--------------------+--------------------+--------------------+--------------------+--------------------+

+--------------+----------------+---------------+--------------+
| **Benchmark  | **Geometry**   | **Critical    | **Exact**    |
| (Sood et     |                | dimension**   | :math:`k`    |
| al. [7])**   |                | :math:`r_{c}` |              |
|              |                | **(cm)**      |              |
+==============+================+===============+==============+
| PUb-1-0-SL   | bare slab,     | 2.256751      | 1            |
| (problem 6)  | half-thickness |               |              |
+--------------+----------------+---------------+--------------+
| PUb-1-0-SP   | bare sphere,   | 6.082547      | 1            |
| (problem 8)  | radius         |               |              |
+--------------+----------------+---------------+--------------+
| Ua-1-0-SL    | bare slab,     | 2.872934      | 1            |
| (problem 12) | half-thickness |               |              |
+--------------+----------------+---------------+--------------+
| Ua-1-0-SP    | bare sphere,   | 7.428998      | 1            |
| (problem 14) | radius         |               |              |
| — a          |                |               |              |
| *one-group   |                |               |              |
| Godiva*      |                |               |              |
+--------------+----------------+---------------+--------------+

Part 0 — Foundations in brief
=============================

   **In simple words.** Neutrons fly in straight lines, hit nuclei,
   scatter, get absorbed or cause fission. The *transport equation* is a
   book-keeping rule for all of that: what comes in minus what goes out.
   We can solve it in two ways — by **following many random neutrons**
   (Monte Carlo) or by **chopping space, angle and energy into small
   pieces and solving equations on them** (deterministic methods). The
   hydrogen atom is our second test problem, because its exact answers
   are known.

0.1 The linear Boltzmann transport equation
-------------------------------------------

Neutrons do not interact with each other, so their population obeys a
*linear* balance equation in the six-dimensional phase space of position
:math:`\mathbf{r}`, direction :math:`\Omega` and energy :math:`E`. In
steady state, with isotropic fission emission [1, Sec. 1-5]:

.. math:: \Omega \cdot \nabla\psi\left( \mathbf{r},\Omega,E \right) + \Sigma_{t}\left( \mathbf{r},E \right)\,\psi = \int_{0}^{\infty}\int_{4\pi}^{}\Sigma_{s}\left( \mathbf{r},E' \rightarrow E,\Omega' \cdot \Omega \right)\,\psi\left( \mathbf{r},\Omega',E' \right)\, d\Omega'dE' + \frac{\chi(E)}{4\pi k}\int_{0}^{\infty}\nu\Sigma_{f}\left( \mathbf{r},E' \right)\phi\left( \mathbf{r},E' \right)\, dE' + \frac{S\left( \mathbf{r},E \right)}{4\pi}\quad\quad(0.1)

The left side is loss by streaming and collision; the right side is gain
by in-scattering, fission and an external source :math:`S`. Two classes
of problem follow:

- **Fixed-source problems** (:math:`S \neq 0`, no :math:`1/k`):
  shielding, detector response, the Cf-252 problem of Chapter 7. In a
  subcritical medium the solution is unique.
- **Eigenvalue problems** (:math:`S = 0`): find the largest :math:`k`
  for which a non-negative solution exists. :math:`k = 1` is
  criticality; the eigenfunction is the fundamental-mode flux (the
  Godiva problem).

With the vacuum boundary condition
:math:`\psi\left( \mathbf{r}_{s},\Omega,E \right) = 0` for
:math:`\Omega \cdot \mathbf{n} < 0`, Eq. (0.1) is well posed [1, Sec.
1-5]. The **adjoint** equation [1, Sec. 1-6] reverses the direction of
streaming and scattering; its solution :math:`\psi^{\dagger}` is the
*importance* of a neutron to a chosen response and is the key to
perturbation theory and to the hybrid methods of Chapter 8 [13].

**One-group, one-dimensional form.** Integrating over energy with
isotropic scattering, and restricting to a slab, gives the equation
solved by most codes in these notes:

.. math:: \mu\frac{\partial\psi(x,\mu)}{\partial x} + \Sigma_{t}\psi(x,\mu) = \frac{1}{2}\left\lbrack \Sigma_{s}\phi(x) + \frac{\nu\Sigma_{f}}{k}\phi(x) + S(x) \right\rbrack,\quad\quad\phi(x) = \int_{- 1}^{1}\psi(x,\mu)\, d\mu.\quad\quad(0.2)

**Integral form.** Treating the right-hand side of (0.2) as a known
emission density :math:`q(x)` and integrating along the characteristic
gives the integral transport equation [1, Secs. 5-2 and 5-3]

.. math:: \phi(x) = \int\frac{1}{2}E_{1}\left( \Sigma_{t}|x - x'| \right)\, q(x')\, dx',\quad\quad E_{n}(z) = \int_{1}^{\infty}e^{- zt}t^{- n}dt\quad\text{(DLMF 8.19 [9])}.\quad\quad(0.3)

Equation (0.2) is the starting point of the discrete-ordinates,
:math:`P_{N}` and finite-element methods; Eq. (0.3) is the starting
point of the collision-probability method and — read as an expectation
over random flights — of Monte Carlo.

0.2 The two ways to solve it
----------------------------

+-------------------+---------------------------------+-----------------------------------+
|                   | **Deterministic**               | **Monte Carlo**                   |
+===================+=================================+===================================+
| What is           | the *equation*: phase space is  | nothing in the equation; the      |
| approximated      | discretised (energy groups,     | *answer* is a sample mean         |
|                   | angles, mesh)                   |                                   |
+-------------------+---------------------------------+-----------------------------------+
| Error             | discretisation (truncation)     | statistical,                      |
|                   | error,                          | :math:`\sigma \propto N^{- 1/2}`, |
|                   | :math:`O\left( h^{p} \right)`,  | plus data/model error             |
|                   | :math:`O\left( N^{- q} \right)` |                                   |
+-------------------+---------------------------------+-----------------------------------+
| Output            | the whole solution :math:`\psi` | only the quantities that are      |
|                   | everywhere                      | tallied                           |
+-------------------+---------------------------------+-----------------------------------+
| Geometry          | mesh-bound                      | exact (combinatorial / CSG)       |
+-------------------+---------------------------------+-----------------------------------+
| Typical failure   | ray effects, negative fluxes,   | undersampling, unconverged        |
|                   | false convergence               | source, correlated errors         |
+-------------------+---------------------------------+-----------------------------------+

Both families need the same nuclear data; both need verification against
problems with known answers. The one-group benchmarks of Sood, Forster
and Parsons [7] give *exact* transport answers and are used throughout.

.. figure:: media/rId22.png
   :width: 5.13333in

   What each family discretises: a deterministic method fixes a mesh and    a set of directions; Monte Carlo samples positions and directions at    random.

0.3 Minimal quantum mechanics: the hydrogen atom
------------------------------------------------

The Schrödinger equation is an eigenvalue problem of the same
mathematical type as the reactor :math:`k`-problem: a self-adjoint
operator, a discrete spectrum, orthogonal eigenfunctions. For hydrogen,
separating :math:`\psi_{nlm} = R_{nl}(r)Y_{l}^{m}(\theta,\varphi)` and
writing :math:`u = rR` gives the radial equation [5, Sec. 4.2] (atomic
units)

.. math:: - \frac{1}{2}u''(r) + \left\lbrack \frac{l(l + 1)}{2r^{2}} - \frac{1}{r} \right\rbrack u(r) = E\, u(r),\quad\quad u(0) = 0,\ u(\infty) = 0.\quad\quad(0.4)

Its bound-state eigenvalues [5, Eq. 4.70] and normalised eigenfunctions
are

.. math:: E_{n} = - \frac{1}{2n^{2}}\ \text{hartree} = - \frac{13.6\ \text{eV}}{n^{2}},\quad\quad R_{nl}(r) = \sqrt{(\frac{2}{n})^{3}\frac{(n - l - 1)!}{2n\,(n + l)!}}\mspace{6mu} e^{- r/n}(\frac{2r}{n})^{l}L_{n - l - 1}^{(2l + 1)}\left( \frac{2r}{n} \right),\quad\quad(0.5)

with :math:`L_{m}^{(\alpha)}` the generalised Laguerre polynomials in
the modern convention (DLMF 18.3, 18.5.12 [9]). *Caution:* Griffiths’
first edition [5, Eqs. 4.86–4.88, Table 4.5] uses the older convention
:math:`L_{q - p}^{p}(x) = ( - 1)^{p}\, q!\, L_{q - p}^{(p)}(x)`, which
changes the normalisation constant; mixing the two conventions is a
classic source of wrong normalisation factors. Equation (0.5) has been
checked numerically against our finite-difference eigenvectors (Section
2.5). Their **generating function** (DLMF 18.12.13 [9])

.. math:: \sum_{m = 0}^{\infty}L_{m}^{(\alpha)}(x)\, z^{m} = (1 - z)^{- \alpha - 1}\exp\left( \frac{- xz}{1 - z} \right),\quad\quad|z| < 1,\quad\quad(0.6)

delivers the three-term recurrence used in our codes (DLMF 18.9.13), the
orthogonality
:math:`\int_{0}^{\infty}x^{\alpha}e^{- x}L_{m}^{(\alpha)}L_{m'}^{(\alpha)}dx = \Gamma(m + \alpha + 1)\delta_{mm'}/m!`
(DLMF 18.3) and hence the normalisation in (0.5). Orthonormality of the
radial functions,
:math:`\int_{0}^{\infty}u_{nl}u_{n'l}\, dr = \delta_{nn'}` [5, Eq.
4.90], is the test we impose on every numerical eigenvector in Chapters
1 and 2.

.. figure:: media/rId26.png
   :width: 4.08333in

   The Coulomb potential, the effective potential for :math:`l = 1` and    the first four bound levels of hydrogen.

The hydrogen atom is used here as the *quantum* verification problem:
Monte Carlo attacks it through the variational principle (Chapter 1) and
deterministic methods through matrix eigenvalue problems (Chapter 2).

**Key points to remember.** (1) The transport equation is a balance:
streaming + collisions = scattering + fission + source. (2) Fixed-source
problems ask “how many neutrons arrive here?”; eigenvalue problems ask
“is the system critical (:math:`k = 1`)?”. (3) Monte Carlo approximates
the *answer* by sampling; deterministic methods approximate the
*equation* by discretising. (4) Hydrogen has exact eigenvalues
:math:`E_{n} = - 1/\left( 2n^{2} \right)` and orthonormal eigenfunctions
— a perfect check for any eigenvalue solver.

References for Part 0
---------------------

[1] Lewis & Miller, Secs. 1-5, 1-6, 5-2, 5-3. [5] Griffiths, Sec. 4.2,
Eqs. 4.70, 4.86–4.88, 4.90, Table 4.5. [7] Sood, Forster & Parsons,
Tables 5, 11. [9] NIST DLMF §§8.19, 18.3, 18.5, 18.9, 18.12. [13] Wagner
& Haghighat. Full entries in the bibliography.

Chapter 1 — Monte Carlo Methods
===============================

   **In simple words.** Monte Carlo is a *game of chance played by the
   computer*. We follow one neutron at a time: roll a random number to
   decide how far it flies, roll another to decide what happens when it
   hits a nucleus, and keep going until it is absorbed or escapes.
   Repeat a million times and average. The answer is never exact, but
   its error is known and shrinks like :math:`1/\sqrt{N}`: four times
   more neutrons halve the error. The same idea, with a different
   “game”, finds the ground state of hydrogen.

1.1 (a) Theory and illustration
-------------------------------

1.1.1 Monte Carlo as statistical estimation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A Monte Carlo calculation estimates an expectation. If :math:`x` is
distributed with density :math:`f(x)` and :math:`g` is a score function,
then

.. math:: G = E\lbrack g\rbrack = \int g(x)f(x)\, dx \approx {\bar{G}}_{N} = \frac{1}{N}\sum_{i = 1}^{N}g\left( x_{i} \right),\quad\quad x_{i} \sim f.\quad\quad(1.1)

:math:`{\bar{G}}_{N}` is unbiased; by the law of large numbers it
converges to :math:`G`, and by the **central limit theorem** (CLT) [2,
Secs. 2.6–2.8]

.. math:: \sqrt{N}\,\left( {\bar{G}}_{N} - G \right)\ \overset{d}{\rightarrow}\ \mathcal{N}\left( 0,\sigma^{2} \right),\quad\quad\sigma^{2} = Var\lbrack g\rbrack,\quad\quad s_{\bar{G}} = \frac{s}{\sqrt{N}}.\quad\quad(1.2)

The error therefore falls as :math:`N^{- 1/2}` **in any dimension** —
the reason Monte Carlo wins for the six-dimensional transport problem.
The quality of a scheme is summarised by the **figure of merit**
:math:`FOM = 1/\left( R^{2}T \right)`, with
:math:`R = s_{\bar{G}}/\bar{G}` the relative error and :math:`T` the
computing time; since :math:`R^{2} \propto 1/N \propto 1/T`, the FOM is
constant for a given algorithm, and variance reduction aims to increase
it [1, Sec. 7-4], [4].

1.1.2 Sampling
~~~~~~~~~~~~~~

- **Inversion.** If :math:`F` is the cumulative distribution,
  :math:`x = F^{- 1}(\xi)` [2, Sec. 3.1]. The free-flight distance has
  :math:`f(s) = \Sigma_{t}e^{- \Sigma_{t}s}`, so

.. math:: s = - \frac{\ln\xi}{\Sigma_{t}}.\quad\quad(1.3)

- **Isotropic direction:** :math:`\mu = 2\xi_{1} - 1`,
  :math:`\varphi = 2\pi\xi_{2}`,
  :math:`\Omega = \left( \sqrt{1 - \mu^{2}}\cos\varphi,\sqrt{1 - \mu^{2}}\sin\varphi,\mu \right)`.
- **Uniform point in a sphere:** :math:`r = R\,\xi^{1/3}` (inversion of
  :math:`F(r) = r^{3}/R^{3}`).
- **Discrete events:** choose scatter, fission or capture with
  probabilities :math:`\Sigma_{s}/\Sigma_{t}`,
  :math:`\Sigma_{f}/\Sigma_{t}`, :math:`\Sigma_{c}/\Sigma_{t}` using one
  :math:`\xi` [2, Sec. 3.3].
- **Rejection** for distributions without an invertible CDF, such as the
  Watt fission spectrum :math:`f(E) \propto e^{- E/a}\sinh\sqrt{bE}` [2,
  Sec. 3.5]; the algorithm we use in the Geant4 application (Chapter 7)
  was checked by sampling :math:`4 \times 10^{5}` energies: the sample
  means 2.307 MeV (Cf-252, :math:`a = 1.025` MeV, :math:`b = 2.926`
  MeV\ :math:`^{- 1}`) and 2.028 MeV (U-235) agree with the exact Watt
  mean :math:`3a/2 + a^{2}b/4` = 2.306 and 2.031 MeV.
- **Markov-chain sampling** (Metropolis, M(RT)\ :math:`^{2}`) when only
  ratios :math:`f(x')/f(x)` are available [6], [2, Sec. 3.7]: the walker
  proposes :math:`x'` and accepts with probability
  :math:`\min\left\lbrack 1,f(x')/f(x) \right\rbrack`. Detailed balance
  makes :math:`f` the stationary distribution; the price is that
  successive samples are *correlated*.

1.1.3 Neutron transport as a random walk
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The integral form (0.3) of the transport equation is a Neumann series:
the collision density is the sum of contributions of neutrons that have
made :math:`0,1,2,\ldots` collisions. Simulating flights and collisions
with the physical probabilities (“analog” Monte Carlo) samples exactly
this series [1, Sec. 7-3], [2, Secs. 6.1–6.4], [4]. Scores (“tallies”)
convert the random walks into estimates:

- **collision estimator** of the scalar flux in a volume :math:`V`:
  :math:`\hat{\phi} = \frac{1}{NV}\sum_{\text{collisions in }V}^{}\frac{1}{\Sigma_{t}}`;
- **track-length estimator:**
  :math:`\hat{\phi} = \frac{1}{NV}\sum_{\text{tracks in }V}^{}\ell`
  (better in thin or void regions; used in our Geant4 detectors);
- **next-event (point-detector) estimator:**
  :math:`\hat{\phi}\left( \mathbf{r}_{d} \right) = \sum\frac{p\left( \Omega \rightarrow \Omega_{d} \right)\, e^{- \tau}}{\left| \mathbf{r}_{d} - \mathbf{r} \right|^{2}}`
  (MCNP F5, SCALE pointDetector) — unbiased but with infinite variance
  if collisions can occur arbitrarily close to :math:`\mathbf{r}_{d}`
  [1, Sec. 7-7], [4].

.. figure:: media/rId34.png
   :width: 4.66667in

   Analog Monte Carlo in a slab: each history is a random sequence of    free flights (straight lines) and collisions (dots) that ends in    transmission, reflection or absorption.

1.1.4 The :math:`k`-eigenvalue and power iteration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Writing (0.1) as :math:`L\psi = \frac{1}{k}F\psi`, with :math:`L` the
transport-loss-minus-scattering operator and :math:`F` the fission
operator, the source iteration

.. math:: S^{(g + 1)} = \frac{1}{k^{(g)}}FL^{- 1}S^{(g)},\quad\quad k^{(g + 1)} = k^{(g)}\frac{\langle FL^{- 1}S^{(g)}\rangle}{\langle S^{(g)}\rangle}\quad\quad(1.4)

converges to the fundamental mode. Monte Carlo performs exactly this
power iteration, with :math:`L^{- 1}` evaluated by random walks of one
*generation* (cycle) of :math:`N` neutrons [1, Sec. 7-8], [11]. If the
source is expanded in the eigenfunctions :math:`S_{n}` of
:math:`FL^{- 1}`, with eigenvalues
:math:`k_{0} > \left| k_{1} \right| \geq \ldots`,

.. math:: S^{(g)} \propto S_{0} + \sum_{n \geq 1}^{}a_{n}(\frac{k_{n}}{k_{0}})^{g}S_{n},\quad\quad(1.5)

so the error in the *source* decays like
:math:`\left( k_{1}/k_{0} \right)^{g}`. The **dominance ratio**
:math:`DR = k_{1}/k_{0}` controls (i) how many inactive generations are
needed and (ii) how strongly successive generations are correlated
(Section 1.7). The eigenvalue :math:`k` converges faster than the source
shape, because it is a ratio of integrals [11].

.. figure:: media/rId38.png
   :width: 3.85in

   Power iteration: an arbitrary starting source loses its higher    harmonics generation by generation and settles into the fundamental    mode (schematic, dominance ratio 0.6).

.. figure:: media/rId41.png
   :width: 4.2in

   Analog Monte Carlo :math:`k`-eigenvalue algorithm as implemented in    mc_keff.py / mc_keff.f90.

1.2 (b) Analytical scheme
-------------------------

**Expected value of the collision estimator.** Let
:math:`C\left( \mathbf{r} \right)` be the collision density (collisions
per cm\ :math:`^{3}` per source neutron). Since
:math:`C = \Sigma_{t}\phi`, the score :math:`\nu\Sigma_{f}/\Sigma_{t}`
per collision has expectation

.. math:: E\left\lbrack \sum_{\text{coll}}^{}\frac{\nu\Sigma_{f}}{\Sigma_{t}} \right\rbrack = \int\frac{\nu\Sigma_{f}}{\Sigma_{t}}C\, dV = \int\nu\Sigma_{f}\phi\, dV,\quad\quad(1.6)

the number of fission neutrons produced per source neutron, i.e. the
generation multiplication. Dividing by the number of starters gives
:math:`k_{g}` — the estimator used in our codes.

**Survival biasing (implicit capture).** Instead of killing a neutron
with probability :math:`\Sigma_{a}/\Sigma_{t}`, multiply its weight by
:math:`c = \Sigma_{s}/\Sigma_{t}` at every collision. The expected
weight leaving a collision is unchanged (:math:`c \cdot 1`), so the
estimator remains unbiased; the variance falls because the absorption
“coin flip” is removed. When the weight falls below :math:`w_{low}`,
**Russian roulette** keeps the neutron with probability :math:`w/w_{s}`
and resets its weight to :math:`w_{s}` — again preserving the
expectation [1, Sec. 7-6], [4].

**Variational principle (hydrogen).** For any normalisable trial
function :math:`\psi_{\alpha}`,

.. math:: E(\alpha) = \frac{\langle\psi_{\alpha}|H|\psi_{\alpha}\rangle}{\langle\psi_{\alpha}|\psi_{\alpha}\rangle} = \int\frac{\left| \psi_{\alpha} \right|^{2}}{\int\left| \psi_{\alpha} \right|^{2}}\, E_{L}\left( \mathbf{r} \right)\, d^{3}r\  \geq \ E_{0},\quad\quad E_{L} = \frac{H\psi_{\alpha}}{\psi_{\alpha}}.\quad\quad(1.7)

:math:`E(\alpha)` is the mean of the *local energy* over
:math:`\left| \psi_{\alpha} \right|^{2}`, which Metropolis sampling
delivers without knowing the normalisation [2, Sec. 8.1], [6]. For
:math:`\psi_{\alpha} = e^{- \alpha r}`:

.. math:: E_{L}(r) = - \frac{\alpha^{2}}{2} + \frac{\alpha - 1}{r},\quad\quad E(\alpha) = \frac{\alpha^{2}}{2} - \alpha.\quad\quad(1.8)

At :math:`\alpha = 1` the trial function is the exact eigenfunction,
:math:`E_{L} \equiv - 1/2` everywhere and
:math:`Var\left( E_{L} \right) = 0`: the **zero-variance property**. The
same principle — the score is constant when the sampling density equals
the importance — underlies zero-variance transport games [2, Sec. 6.5]
and the CADIS method of Chapter 8.

1.3 (c) Numerical schemes
-------------------------

The :math:`k`-eigenvalue algorithm is shown in the flowchart of Section
1.1. Its ingredients:

1. **Generation loop.** :math:`N` starters; skip :math:`n_{inactive}`
   generations; average :math:`n_{active}`.
2. **History loop.** Free flight (1.3), distance to boundary
   :math:`d_{b}` (slab: :math:`(a - x)/\mu` or :math:`( - a - x)/\mu`;
   sphere:
   :math:`d_{b} = - \mathbf{r} \cdot \Omega + \sqrt{\left( \mathbf{r} \cdot \Omega \right)^{2} - \left( r^{2} - R^{2} \right)}`),
   collision type with one :math:`\xi`.
3. **Fission bank.** :math:`\lfloor\nu/k_{g - 1} + \xi\rfloor` sites per
   fission, so the expected bank size stays :math:`\approx N`; the bank
   is then resampled to exactly :math:`N` sites.
4. **Diagnostics.** :math:`k_{g}`; Shannon entropy
   :math:`H_{g} = - \sum_{j}^{}p_{j}\log_{2}p_{j}` of the source over 20
   spatial bins [11].

The fixed-source code (mc_fixed) follows a normally incident beam
through a slab and scores transmission and reflection, in analog or
survival-biasing mode. The variational code (vmc_h) is shown below.

.. figure:: media/rId47.png
   :width: 3.03333in

   Variational Monte Carlo (Metropolis) algorithm as implemented in    vmc_h.py / vmc_h.f90.

1.4 (d) Codes — Python 3 and Fortran 90
---------------------------------------

Four programs, each in both languages (full listings in Appendix C):

+-------------------+----------------------------------------------+-------------------+
| **Program**       | **Purpose**                                  | **Key routines**  |
+===================+==============================================+===================+
| ``rng.py`` /      | 48-bit LCG                                   | ``next()`` /      |
| ``rng_mod.f90``   | :math:`x_{n + 1} = 5^{19}x_{n}\ mod\ 2^{48}` | ``rng()``:        |
|                   |                                              | product split     |
|                   |                                              | into 24-bit       |
|                   |                                              | halves so every   |
|                   |                                              | intermediate is   |
|                   |                                              | :math:`< 2^{49}`  |
+-------------------+----------------------------------------------+-------------------+
| ``mc_keff``       | analog :math:`k`-eigenvalue, slab/sphere     | ``iso_dir``,      |
|                   |                                              | ``bin_of``,       |
|                   |                                              | generation loop,  |
|                   |                                              | bank resampling   |
+-------------------+----------------------------------------------+-------------------+
| ``mc_fixed``      | beam transmission, analog / implicit capture | history loop,     |
|                   |                                              | Russian roulette  |
+-------------------+----------------------------------------------+-------------------+
| ``vmc_h``         | VMC hydrogen                                 | Metropolis step,  |
|                   |                                              | local energy,     |
|                   |                                              | blocking          |
+-------------------+----------------------------------------------+-------------------+

**The portable generator.** The multiplicative generator with
:math:`g = 5^{19}` and modulus :math:`2^{48}` is the classical MCNP
generator. A direct product :math:`g\, x_{n}` overflows 64-bit integers,
so both codes write :math:`x = x_{h}2^{24} + x_{l}` and
:math:`g = g_{h}2^{24} + g_{l}` and use

.. math:: g\, x\ mod\ 2^{48} = \left\lbrack x_{l}g_{l} + 2^{24}\left( \left( x_{h}g_{l} + x_{l}g_{h} \right)\ mod\ 2^{24} \right) \right\rbrack\ mod\ 2^{48},\quad\quad(1.9)

in which every product is below :math:`2^{48}`. The Fortran kernel is

::

   function rng() result(xi)
     real(dp) :: xi
     integer(i8) :: x_hi, x_lo, mid
     x_hi = state / M24 ;  x_lo = mod(state, M24)
     mid   = mod(x_hi*G_LO + x_lo*G_HI, M24)
     state = mod(x_lo*G_LO + mid*M24, M48)
     xi = real(state, dp) / real(M48, dp)
   end function rng

**The collision kernel** (Python; the Fortran is line-for-line
identical):

::

   while True:
       s = -math.log(r.next()) / SIG_T              # free flight, Eq. (1.3)
       db = distance_to_boundary(p, u)
       if s >= db:
           break                                     # leakage
       p = [p[i] + s * u[i] for i in range(len(p))]
       k_sum += nu * SIG_F / SIG_T                   # collision estimator, Eq. (1.6)
       xi = r.next()
       if xi < p_s:   u = iso_dir()                  # scatter
       elif xi < p_f:                                # fission
           for _ in range(int(nu / k_prev + r.next())):
               new_bank.append(tuple(p))
           break
       else:          break                          # capture

**Cross-check.** Because the two implementations consume random numbers
in the same order, they produce the same histories. For Ua-1-0-SP with
:math:`N = 2000`, 20 inactive and 100 active generations both give
:math:`k = 1.001011`; for the 1000-history, 50-generation test both
print :math:`k = 1.003428 \pm 0.003874` and identical flux shapes;
mc_fixed and vmc_h agree to every printed digit as well. This *bitwise*
agreement is a far stronger test than agreement “within statistics”: any
discrepancy in logic shows up as a different number.

**Build and run.**

::

   gfortran -O2 -ffp-contract=off rng_mod.f90 mc_keff.f90 -o mc_keff
   ./mc_keff sphere 7.428998 Ua 20000 100 500       # python3 mc_keff.py ... same arguments

(``-ffp-contract=off`` forbids fused multiply–add contractions, which
would change rounding and break the bitwise agreement.)

1.5 (e) Verification
--------------------

**Exact critical systems.** Table 1.1 compares :math:`k` with the exact
value 1 for the four benchmarks (:math:`N = 20\, 000`, 100 inactive, 500
active generations; Fortran timings on one core).

+------------+-----------+----------------+------------------------+-----------+
| **Problem  | :math:`k` | :math:`\sigma` | :math:`(k - 1)/\sigma` | **time    |
| [7]**      | **(MC)**  |                |                        | (s)**     |
+============+===========+================+========================+===========+
| PUb-1-0-SL | 0.999188  | 0.000321       | −2.53                  | 1.1       |
+------------+-----------+----------------+------------------------+-----------+
| PUb-1-0-SP | 1.000422  | 0.000371       | +1.14                  | 1.8       |
+------------+-----------+----------------+------------------------+-----------+
| Ua-1-0-SL  | 0.999760  | 0.000346       | −0.69                  | 1.3       |
+------------+-----------+----------------+------------------------+-----------+
| Ua-1-0-SP  | 1.000010  | 0.000360       | +0.03                  | 2.1       |
+------------+-----------+----------------+------------------------+-----------+

*Table 1.1 — Analog Monte Carlo* :math:`k` *against exact transport
solutions.*

Three of four results lie within :math:`1.2\sigma`. The
:math:`- 2.5\sigma` slab result is **not** a bug: rerunning with five
times as many histories per generation gives
:math:`0.999840 \pm 0.000150` (:math:`- 1.1\sigma`), and a different
seed gives :math:`1.000108 \pm 0.000349` (:math:`+ 0.3\sigma`). With
four independent tests, one :math:`2.5\sigma` excursion has a
probability of a few per cent — the student should learn to treat such a
result by *repeating with independent seeds*, not by “fixing” the code.

**Fixed source with an exact answer.** For a pure absorber
(:math:`c = 0`) the transmission is :math:`e^{- T}`; the convergence
study of Section 1.6 uses :math:`T = 2` (:math:`e^{- 2} = 0.135335`).
With scattering (:math:`T = 2`, :math:`c = 0.9`, :math:`10^{6}`
histories) the analog and implicit estimates,
:math:`0.35641 \pm 0.00048` and :math:`0.35697 \pm 0.00041`, agree with
the independent deterministic :math:`S_{16}` first-collision result
:math:`0.35648` of Chapter 2.

**Spatial shape.** The Ua-1-0-SP fundamental mode tallied per unit
volume is compared with diffusion theory in the figure below; Sood et
al. give transport flux ratios only for the slabs, which are checked
with :math:`S_{N}` in Chapter 2.

.. figure:: media/rId52.png
   :width: 3.61667in

   Fundamental-mode flux in the one-group Godiva sphere, Monte Carlo    against diffusion theory. Diffusion predicts :math:`k = 0.952` for    this exactly critical sphere.

**Hydrogen.** VMC gives :math:`E(1.0) = - 0.500000` with zero variance,
and every other :math:`\alpha` lies above :math:`- 1/2` and on the exact
curve :math:`\alpha^{2}/2 - \alpha` within error bars (Table 1.2).

+-----------------------------------+-------------+-------------+-------------+-----------+-------------+-------------+-------------+
| :math:`\alpha`                    | **0.6**     | **0.8**     | **0.9**     | **1.0**   | **1.1**     | **1.2**     | **1.4**     |
+===================================+=============+=============+=============+===========+=============+=============+=============+
| VMC :math:`E(\alpha)`             | −0.4236(52) | −0.4831(27) | −0.4965(14) | −0.500000 | −0.4948(13) | −0.4792(31) | −0.4203(65) |
+-----------------------------------+-------------+-------------+-------------+-----------+-------------+-------------+-------------+
| exact                             | −0.4200     | −0.4800     | −0.4950     | −0.5000   | −0.4950     | −0.4800     | −0.4200     |
| :math:`\alpha^{2}/2 - \alpha`     |             |             |             |           |             |             |             |
+-----------------------------------+-------------+-------------+-------------+-----------+-------------+-------------+-------------+
| Var\ :math:`\left( E_{L} \right)` | 0.0523      | 0.0268      | 0.0082      | 0         | 0.0110      | 0.0490      | 0.2914      |
+-----------------------------------+-------------+-------------+-------------+-----------+-------------+-------------+-------------+

*Table 1.2 — VMC for hydrogen,* :math:`10^{5}` *steps per*
:math:`\alpha`\ *,* :math:`\delta = 1`\ *, blocking errors in
parentheses.*

.. figure:: media/rId55.png
   :width: 5.36667in

   Left: VMC energy versus the variational parameter, with the exact    curve; right: variance of the local energy, which vanishes at the    exact eigenfunction.

1.6 (f) Normalisation, eigen-structure, generating functions, error and convergence
-----------------------------------------------------------------------------------

**Normalisation.** Monte Carlo tallies are normalised *per source
particle*. In a fixed-source problem the physical rate follows by
multiplying with the source strength (for Cf-252 the neutron emission
rate per microgram [VERIFY: ≈ 2.3×10⁶ n s⁻¹ µg⁻¹]). In a
:math:`k`-calculation tallies are per fission-source neutron; the
absolute level is fixed only by the reactor power. Because the
Metropolis algorithm samples :math:`|\psi|^{2}` up to a constant, VMC
never needs :math:`\int|\psi|^{2}` — the normalisation cancels in (1.7).

**Eigenvalues and eigenfunctions.** The Monte Carlo
:math:`k`-calculation is a stochastic power iteration (1.4); its output
is the largest eigenvalue :math:`k_{0}` and the fundamental
eigenfunction (the converged fission source). Higher modes are not
computed, but they set the convergence rate through the dominance ratio,
Eq. (1.5). For the one-group diffusion model of a slab of half-width
:math:`a` the modes are :math:`\cos B_{n}x` with
:math:`B_{n} = (2n + 1)\pi/\left( 2\tilde{a} \right)` and

.. math:: k_{n} = \frac{\nu\Sigma_{f}}{\Sigma_{a} + DB_{n}^{2}},\quad\quad DR = \frac{k_{1}}{k_{0}} = \frac{1 + L^{2}B_{0}^{2}}{1 + 9L^{2}B_{0}^{2}},\quad L^{2} = \frac{D}{\Sigma_{a}},\quad\quad(1.10)

which approaches 1 for large, loosely coupled systems: the 60 cm PUb
slab used below has :math:`DR \approx 0.95`, the small benchmark slabs
about 0.4 (Chapter 2).

**Generating functions.** Two generating functions are central to Monte
Carlo.

1. *The characteristic function*
   :math:`\varphi_{g}(t) = E\left\lbrack e^{itg} \right\rbrack`. The
   characteristic function of
   :math:`\sqrt{N}\left( {\bar{G}}_{N} - G \right)` is
   :math:`\left\lbrack \varphi_{g - G}\left( t/\sqrt{N} \right) \right\rbrack^{N} = \left\lbrack 1 - \sigma^{2}t^{2}/2N + o(1/N) \right\rbrack^{N} \rightarrow e^{- \sigma^{2}t^{2}/2}`,
   which is the proof of the CLT (1.2) [2, Secs. 2.7–2.8]. The cumulant
   generating function :math:`\ln\varphi` also shows that the next
   correction is proportional to the skewness\ :math:`/\sqrt{N}` — the
   reason MC confidence intervals are unreliable for heavy-tailed scores
   (Section 1.7).
2. *The probability generating function of the fission multiplicity,*
   :math:`G(z) = \sum_{\nu}^{}p_{\nu}z^{\nu}`. Its derivatives give the
   factorial moments, :math:`\bar{\nu} = G'(1)` and
   :math:`\overline{\nu(\nu - 1)} = G''(1)`. The second factorial moment
   controls the correlated “bursts” of neutrons from one fission, which
   neutron-multiplicity counters (He-3 detectors around a Cf-252 source,
   as in Chapter 7) exploit; for Cf-252 spontaneous fission
   :math:`\bar{\nu} \approx 3.76` [VERIFY against an evaluated data
   file]. Our one-group codes use the simplest unbiased multiplicity
   sampling, :math:`\lfloor\nu/k + \xi\rfloor`, which preserves
   :math:`\bar{\nu}` but not :math:`G''(1)` — harmless for :math:`k`,
   wrong for multiplicity-counting tallies.

**Convergence theory and observed order.** For an unbiased estimator the
root-mean-square error is :math:`\sigma/\sqrt{N}`, so the theoretical
order is :math:`- 1/2` in :math:`N`. The figure below shows the RMS
error over 20 independent seeds for the pure-absorber transmission
(:math:`T = 2`); the fitted slope is **−0.493**, against the theoretical
−0.5, and the code’s own error estimate (mean of the 20
:math:`s/\sqrt{N}` values) lies on the measured RMS error — the variance
estimator is itself unbiased here because histories are independent.

.. figure:: media/rId59.png
   :width: 3.61667in

   Observed versus theoretical order of convergence for Monte Carlo.

**Efficiency (FOM).** Table 1.3 shows the effect of survival biasing
with Russian roulette (:math:`w_{low} = 0.1`, :math:`w_{s} = 0.5`;
:math:`10^{6}` histories, Fortran).

+-----------+-----------+--------------+----------+--------------+------------+----------+
| :math:`T` | :math:`c` | **Tr         | **FOM    | **Tr         | **FOM      | **gain** |
| **(mfp)** |           | (analog)**   | analog** | (implicit)** | implicit** |          |
+===========+===========+==============+==========+==============+============+==========+
| 2         | 0.9       | 0.35641(48)  | 4.4×10⁶  | 0.35697(41)  | 6.7×10⁶    | 1.5      |
+-----------+-----------+--------------+----------+--------------+------------+----------+
| 5         | 0.9       | 0.07665(27)  | 4.7×10⁵  | 0.07682(19)  | 7.5×10⁵    | 1.6      |
+-----------+-----------+--------------+----------+--------------+------------+----------+
| 10        | 0.9       | 0.005543(74) | 2.3×10⁴  | 0.005624(42) | 6.4×10⁴    | 2.8      |
+-----------+-----------+--------------+----------+--------------+------------+----------+
| 10        | 0.5       | 0.000125(11) | 2.0×10³  | 0.000153(9)  | 3.1×10³    | 1.5      |
+-----------+-----------+--------------+----------+--------------+------------+----------+

*Table 1.3 — Figure of merit for analog and survival-biased Monte Carlo.
The FOM drops by more than three orders of magnitude between 2 and 10
mean free paths: the deep-penetration problem.*

Survival biasing helps, most in the thick, highly scattering case, but
cannot cure deep penetration: what is needed is importance sampling that
pushes particles *towards* the detector — weight windows generated from
an adjoint (deterministic) calculation, i.e. CADIS (Chapter 8) [13].

1.7 (g) Known faults and pitfalls — with demonstrations
-------------------------------------------------------

**Pitfall 1 — unconverged fission source.** In a large system the source
shape converges as :math:`{DR}^{g}`. In a PUb slab of half-thickness 60
cm (DR ≈ 0.95) we started all neutrons at :math:`x = 0.98a`. Within ten
generations :math:`k_{g}` looked “reasonable” (mean 1.92, against 2.28
at convergence), but the Shannon entropy took **≈ 100 generations** to
reach its plateau. Any tally accumulated before that is biased. The cure
is to monitor :math:`H_{g}`, not just :math:`k_{g}`, and to start from a
source spread over all fissile material [11].

.. figure:: media/rId63.png
   :width: 5.36667in

   Pitfall: :math:`k_{g}` converges long before the source distribution;    the Shannon entropy reveals it.

**Pitfall 2 — correlated generations make error bars too small.** The
textbook error :math:`s/\sqrt{n_{active}}` assumes independent
generations; power iteration correlates them. We ran 30 independent
replicas of the 60 cm slab (:math:`N = 500`, 60 inactive, 200 active)
and compared the *true* scatter of the replica means with the *quoted*
:math:`\sigma`:

+-----------------+----------------+----------------+--------------+
| **Tally**       | **quoted**     | **true**       | **ratio**    |
|                 | :math:`\sigma` | :math:`\sigma` |              |
|                 | **(mean of     | **(spread of   |              |
|                 | 30)**          | 30 replicas)** |              |
+=================+================+================+==============+
| :math:`k_{eff}` | 0.00598        | 0.00618        | **1.03**     |
| (global)        |                |                |              |
+-----------------+----------------+----------------+--------------+
| flux in bin 2   | 0.00911        | 0.0711         | **7.8**      |
| of 20 (local)   |                |                |              |
+-----------------+----------------+----------------+--------------+

The global :math:`k` is almost insensitive, but the local flux has a
lag-1 autocorrelation of 0.74 between generations and its error bar is
too small by a factor of eight. This is the classic real-world failure
of Monte Carlo criticality calculations [11].

**Pitfall 3 — correlated Markov-chain samples (VMC).** With a small
Metropolis step (:math:`\delta = 0.2`, acceptance 0.96) the naive error
of :math:`E` is :math:`2.0 \times 10^{- 4}`, but the blocking analysis
plateaus at :math:`2.8 \times 10^{- 3}` — **14 times larger**. Always
analyse the error as a function of block size and quote the plateau.

.. figure:: media/rId66.png
   :width: 3.61667in

   Pitfall: naive error versus blocked error for correlated Metropolis    samples.

**Pitfall 4 — a bad random-number generator.** Kalos and Whitlock’s
example generator
:math:`x_{n + 1} = \left( 2^{18} + 1 \right)x_{n} + 1\ mod\ 2^{35}` [2,
Eq. 9.22, Sec. 9.3.2] puts all consecutive pairs on two lines (figure
below). Remarkably, it still estimates :math:`\pi` from
:math:`P\left( \xi_{1}^{2} + \xi_{2}^{2} < 1 \right)` acceptably (3.1445
against 3.1426 for the good generator, :math:`2 \times 10^{5}` pairs) —
the lesson is that *passing one test proves nothing*; a transport
calculation that uses consecutive pairs (direction cosines!) would be
badly wrong.

.. figure:: media/rId69.png
   :width: 4.2in

   Pitfall: consecutive pairs from a good and a bad linear congruential    generator.

**Further pitfalls (discussed in the exercises).** (i) Point detectors
inside or next to scattering media have infinite variance unless an
exclusion sphere is used; (ii) a tally with a few huge scores (heavy
tail) can look converged while being biased — check the variance of the
variance and the FOM history [4]; (iii) the population-control step
introduces an :math:`O(1/N)` bias in :math:`k`; (iv) Monte Carlo cannot
detect errors in the *nuclear data* — the one-group “Godiva” sphere is
exactly critical by construction, the real Godiva only within the data
uncertainty.

**Key points to remember.** (1) Sample distances with
:math:`s = - \ln\xi/\Sigma_{t}`, directions isotropically, events by
their probabilities. (2) The error falls as :math:`1/\sqrt{N}` in any
dimension; the figure of merit :math:`1/\left( R^{2}T \right)` measures
efficiency. (3) A :math:`k`-calculation is a power iteration over
generations: discard inactive generations until the Shannon entropy is
flat. (4) Error bars assume independent samples — correlated generations
or Metropolis steps make them too small. (5) A good random-number
generator is essential; passing one test proves nothing.

1.8 (h) Exercises (solutions in Appendix A)
-------------------------------------------

**1.1** Derive the sampling rule :math:`r = R\xi^{1/3}` for a uniform
point in a sphere, and the rule for a point uniformly distributed on its
surface.

**1.2** Show that the collision estimator
:math:`\sum\nu\Sigma_{f}/\Sigma_{t}` and the absorption estimator (score
:math:`\nu\Sigma_{f}/\Sigma_{a}` at each absorption) have the same
expectation. Which has the smaller variance in a highly scattering
medium?

**1.3** For the pure absorber, the analog transmission score is
Bernoulli with :math:`p = e^{- T}`. Derive the relative error after
:math:`N` histories and the number of histories needed for 1% relative
error at :math:`T = 2`, 5, 10 mean free paths.

**1.4** Prove that survival biasing with Russian roulette is unbiased,
and show why it does *not* change the FOM for a pure absorber.

**1.5** Show that for :math:`\psi_{\alpha} = e^{- \alpha r}`,
:math:`E_{L} = - \alpha^{2}/2 + (\alpha - 1)/r`, and derive
:math:`E(\alpha)` and
:math:`Var\left( E_{L} \right) = (\alpha - 1)^{2}\langle r^{- 2}\rangle - \left\lbrack (\alpha - 1)\langle r^{- 1}\rangle \right\rbrack^{2}`
in closed form.

**1.6** Use the Gaussian trial function
:math:`\psi_{\beta} = e^{- \beta r^{2}}` to find the optimal
:math:`\beta` and the variational energy. By how much does it exceed
:math:`- 1/2`?

**1.7** Using Eq. (1.10), compute the dominance ratio of a one-group PUb
slab of half-thickness 60 cm and estimate the number of generations
needed to reduce a first-harmonic source error by :math:`10^{- 3}`.
Compare with the entropy figure.

**1.8** Given the multiplicity distribution :math:`p_{0},\ldots,p_{6}`
of a fissioning nuclide, write :math:`G(z)`, and express
:math:`\bar{\nu}` and the Diven factor
:math:`D = \overline{\nu(\nu - 1)}/{\bar{\nu}}^{2}` in terms of
:math:`G`.

References for Chapter 1
------------------------

[1] Lewis & Miller (1984), Secs. 7-3 (pp. 309 ff.), 7-4, 7-6 (p. 327
ff.), 7-7, 7-8 (p. 350 ff.). [2] Kalos & Whitlock (2008), Secs. 2.6–2.8,
3.1, 3.3, 3.5, 3.7, 6.1–6.5, 8.1, 9.3.2 (Eq. 9.22). [4] Lux & Koblinger
(1991), Chs. 3, 6, 7. [6] Metropolis et al. (1953). [7] Sood, Forster &
Parsons (2003), Tables 5, 11, problems 6, 8, 12, 14. [11] Brown (2006).
[13] Wagner & Haghighat (1998).

Chapter 2 — Deterministic Methods and Their Solutions
=====================================================

   **In simple words.** Deterministic methods do not play games: they
   cut the problem into small pieces — space into cells, angle into a
   few directions, energy into groups — and solve the resulting
   algebraic equations exactly. The answer has no statistical noise, but
   it carries a *discretisation error* that shrinks as the pieces get
   smaller. Diffusion theory is the simplest such method; discrete
   ordinates (:math:`S_{N}`), :math:`P_{N}` and collision probabilities
   are more accurate transport methods.

2.1 (a) Theory and illustration: the family of deterministic solvers
--------------------------------------------------------------------

A deterministic method replaces the continuous phase space of Eq. (0.1)
by a finite set of unknowns and solves the resulting algebraic system.
The choices are made variable by variable [1, Chs. 2–6], [3, Chs. 4, 5,
7].

**Energy — the multigroup approximation** [1, Sec. 2-2]. Energy is
divided into :math:`G` groups; cross sections are flux-weighted averages
within each group. The result is a set of coupled one-speed equations,
solved by *outer* iterations over fission (power iteration) and *inner*
iterations over within-group scattering. All codes in this chapter are
one-group, which isolates the angular and spatial approximations; the
multigroup structure adds only a loop.

**Angle — four routes.**

+-----------------+------------------------------------------------------------------------------------+--------------+-------------------------+
| **Method**      | **Angular representation**                                                         | **Strength** | **Weakness**            |
+=================+====================================================================================+==============+=========================+
| Diffusion       | :math:`\psi \approx \frac{1}{4\pi}\left( \phi + 3\Omega \cdot \mathbf{J} \right)`, | cheap,       | wrong near boundaries,  |
| (:math:`P_{1}`) | Fick’s law :math:`\mathbf{J} = - D\nabla\phi`                                      | smooth, the  | sources, voids, strong  |
|                 |                                                                                    | workhorse of | absorbers; small        |
|                 |                                                                                    | core design  | systems                 |
|                 |                                                                                    | [3, Ch. 5]   |                         |
+-----------------+------------------------------------------------------------------------------------+--------------+-------------------------+
| :math:`P_{N}`   | Legendre / spherical-harmonic expansion to order :math:`N` [1, Sec. 3-2]           | rotationally | coupled equations,      |
| (spherical      |                                                                                    | invariant:   | oscillatory (Gibbs)     |
| harmonics)      |                                                                                    | no ray       | solutions in voids      |
|                 |                                                                                    | effects      |                         |
+-----------------+------------------------------------------------------------------------------------+--------------+-------------------------+
| :math:`S_{N}`   | collocation at :math:`N` directions :math:`\mu_{n}` with weights :math:`w_{n}` [1, | simple       | ray effects in 2-D/3-D, |
| (discrete       | Chs. 3–4]                                                                          | sweeps, any  | negative fluxes         |
| ordinates)      |                                                                                    | order, the   |                         |
|                 |                                                                                    | production   |                         |
|                 |                                                                                    | method       |                         |
|                 |                                                                                    | (PARTISN,    |                         |
|                 |                                                                                    | Denovo,      |                         |
|                 |                                                                                    | XSDRNPM)     |                         |
+-----------------+------------------------------------------------------------------------------------+--------------+-------------------------+
| Integral        | angle integrated analytically, Eq. (0.3) [1, Ch. 5]                                | exact in     | dense                   |
| transport /     |                                                                                    | angle for    | :math:`N_{regions}^{2}` |
| collision       |                                                                                    | flat         | matrices;               |
| probabilities   |                                                                                    | sources;     | geometry-specific       |
| (CP)            |                                                                                    | lattice-cell | kernels                 |
|                 |                                                                                    | codes        |                         |
+-----------------+------------------------------------------------------------------------------------+--------------+-------------------------+

Two further families are described briefly. The **even-parity /
finite-element** method [1, Ch. 6] splits :math:`\psi` into even and odd
parts in :math:`\Omega`, giving a second-order, self-adjoint equation
that is discretised by variational finite elements — attractive for
unstructured meshes. The **method of characteristics** (MOC) integrates
the transport equation exactly along many parallel tracks across a
flat-source mesh; it is the standard method of modern lattice codes.
**Nodal methods** [3, Ch. 5, subsections on iterative solution and nodal
methods, pp. 188–200] solve diffusion (or simplified transport) on
coarse nodes using transverse integration and polynomial or analytic
expansions.

**Space.** Finite differences (diamond difference for :math:`S_{N}`),
finite volumes (our diffusion code), finite elements (even parity),
flat-source regions (CP, MOC).

**Iteration and acceleration** [1, Sec. 3-5], [8]. The source iteration
converges with spectral radius :math:`\rho = c` for an infinite medium;
it is hopeless for :math:`c \rightarrow 1`. Diffusion synthetic
acceleration (DSA) corrects each transport sweep with a diffusion solve
and reduces :math:`\rho` to at most :math:`0.2247c` [8]. Coarse-mesh
rebalance, the :math:`P_{1}` synthetic acceleration of Voloschenko
consistent with weighted nodal schemes [10], and Krylov methods are
alternatives.

.. figure:: media/rId76.png
   :width: 4.08333in

   Logic of a discrete-ordinates :math:`k`-eigenvalue solver: outer    power iteration, inner source iteration, sweeps, optional DSA    (sn_slab.py / sn_slab.f90).

2.2 (b) Analytical schemes and derivations
------------------------------------------

2.2.1 Legendre expansion, :math:`P_{N}` and diffusion
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Expand the slab angular flux in Legendre polynomials,
:math:`\psi(x,\mu) = \sum_{l = 0}^{N}\frac{2l + 1}{2}\phi_{l}(x)P_{l}(\mu)`,
with :math:`\phi_{0} = \phi` and :math:`\phi_{1} = J`. The polynomials
follow from the **generating function** (DLMF 18.12.11 [9])

.. math:: \frac{1}{\sqrt{1 - 2\mu t + t^{2}}} = \sum_{l = 0}^{\infty}P_{l}(\mu)\, t^{l},\quad\quad(2.1)

whose derivative in :math:`t` gives the recurrence (DLMF 18.9.1)

.. math:: (l + 1)P_{l + 1}(\mu) = (2l + 1)\,\mu P_{l}(\mu) - l\, P_{l - 1}(\mu).\quad\quad(2.2)

Multiplying (0.2) by :math:`P_{l}(\mu)`, integrating over :math:`\mu`
and using (2.2) to remove :math:`\mu P_{l}` gives the :math:`P_{N}`
equations

.. math:: \frac{l + 1}{2l + 1}\frac{d\phi_{l + 1}}{dx} + \frac{l}{2l + 1}\frac{d\phi_{l - 1}}{dx} + \Sigma_{t}\phi_{l} = \Sigma_{s,l}\phi_{l} + \delta_{l0}\, Q,\quad\quad l = 0,\ldots,N,\ \ \phi_{N + 1} = 0.\quad\quad(2.3)

For :math:`N = 1`, with isotropic scattering, the :math:`l = 1` equation
is Fick’s law :math:`J = - \frac{1}{3\Sigma_{t}}\phi'` and the
:math:`l = 0` equation becomes the **diffusion equation**

.. math:: - \frac{d}{dx}\left( D\frac{d\phi}{dx} \right) + \Sigma_{a}\phi = \frac{1}{k}\nu\Sigma_{f}\phi,\quad\quad D = \frac{1}{3\Sigma_{tr}}.\quad\quad(2.4)

At a free surface the exact transport solution extrapolates linearly to
zero at :math:`z_{0} = 0.7104\,\lambda_{tr}` [3, Eq. 5-14]; our solver
uses the Marshak condition :math:`\phi/2 + D\phi' = 0`
(i.e. :math:`z_{0} = \frac{2}{3}\lambda_{tr}`), the natural boundary
condition of :math:`P_{1}`.

**Diffusion eigen-solution.** In a homogeneous bare body (2.4) reduces
to the Helmholtz problem :math:`\nabla^{2}\phi + B^{2}\phi = 0` [3, Ch.
5 §IV]:

.. math:: \text{slab: }\phi_{n} = \cos B_{n}x,\quad\tan\left( B_{n}a \right) = \frac{1}{2DB_{n}};\quad\quad\text{sphere: }\phi_{n} = \frac{\sin B_{n}r}{r},\quad 1 - B_{n}R\cot B_{n}R = \frac{R}{2D};\quad\quad k_{n} = \frac{\nu\Sigma_{f}}{\Sigma_{a} + DB_{n}^{2}}.\quad\quad(2.5)

The eigenfunctions are orthogonal,
:math:`\int_{0}^{a}\cos B_{m}x\cos B_{n}x\, dx = 0` for
:math:`m \neq n`, and complete; any initial flux in the power iteration
decays towards :math:`\phi_{0}` as
:math:`\left( k_{1}/k_{0} \right)^{i}`.

2.2.2 Discrete ordinates and Gauss quadrature
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Collocating (0.2) at :math:`N` directions and replacing
:math:`\int d\mu` by :math:`\sum_{n}^{}w_{n}` gives the :math:`S_{N}`
equations [1, Sec. 3-2]

.. math:: \mu_{n}\frac{d\psi_{n}}{dx} + \Sigma_{t}\psi_{n} = \frac{1}{2}\left\lbrack \Sigma_{s}\sum_{m}^{}w_{m}\psi_{m} + \frac{\nu\Sigma_{f}}{k}\sum_{m}^{}w_{m}\psi_{m} + S \right\rbrack.\quad\quad(2.6)

With **Gauss–Legendre** nodes — the zeros of :math:`P_{N}` — and weights
:math:`w_{n} = 2/\left\lbrack \left( 1 - \mu_{n}^{2} \right)P_{N}'\left( \mu_{n} \right)^{2} \right\rbrack`
(DLMF 3.5(v), 18.2) the quadrature integrates polynomials of degree
:math:`2N - 1` exactly, and in slab geometry with isotropic scattering
:math:`S_{N}` is equivalent to :math:`P_{N - 1}` [1, Sec. 3-2]. At a
vacuum boundary, however, :math:`\psi(\mu)` is *discontinuous* at
:math:`\mu = 0` (zero for incoming, finite for outgoing directions) and
a full-range rule converges only algebraically. **Double-Gauss** (Gauss
on each half-range) integrates half-range moments — the quantities that
enter leakage — exactly and restores rapid convergence; this is
demonstrated in Section 2.6.

2.2.3 Diamond difference
~~~~~~~~~~~~~~~~~~~~~~~~

Integrating (2.6) over cell :math:`i` of width :math:`\Delta_{i}` gives
the exact balance [1, Eqs. 3-36, 3-37]

.. math:: \mu_{n}\left( \psi_{i + 1/2,n} - \psi_{i - 1/2,n} \right) + \Sigma_{t}\Delta_{i}\psi_{i,n} = \Delta_{i}q_{i,n},\quad\quad(2.7)

and the **diamond-difference** closure
:math:`\psi_{i,n} = \frac{1}{2}\left( \psi_{i + 1/2,n} + \psi_{i - 1/2,n} \right)`
[1, Eq. 3-39] yields, for :math:`\mu_{n} > 0` [1, Eqs. 3-40, 3-41],

.. math:: \psi_{i,n} = \frac{q_{i,n} + \frac{2\left| \mu_{n} \right|}{\Delta_{i}}\psi_{i - 1/2,n}}{\Sigma_{t} + \frac{2\left| \mu_{n} \right|}{\Delta_{i}}},\quad\quad\psi_{i + 1/2,n} = 2\psi_{i,n} - \psi_{i - 1/2,n},\quad\quad(2.8)

and the mirror image for :math:`\mu_{n} < 0` [1, Eqs. 3-42, 3-43].

.. figure:: media/rId82.png
   :width: 5.13333in

   Left: the eight :math:`S_{8}` Gauss–Legendre directions; right: the    diamond-difference cell, in which the cell-average flux is the mean    of the two edge fluxes.

The scheme is second-order accurate and conserves particles, but for a
source-free cell it predicts
:math:`\psi_{out}/\psi_{in} = (1 - \tau/2\mu)/(1 + \tau/2\mu)`,
:math:`\tau = \Sigma_{t}\Delta`, which is **negative** when
:math:`\tau > 2\mu` (Section 2.7).

2.2.4 Fourier analysis of source iteration and DSA — the eigenvalues of the iteration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Consider an infinite homogeneous medium and an error mode
:math:`\epsilon^{\ell}(x) = \omega^{\ell}e^{i\lambda\Sigma_{t}x}`. One
transport sweep multiplies it by [8, Sec. 2]

.. math:: \omega_{SI}(\lambda) = c\int_{0}^{1}\frac{d\mu}{1 + \lambda^{2}\mu^{2}} = c\,\frac{\arctan\lambda}{\lambda},\quad\quad\rho_{SI} = \sup_{\lambda}\left| \omega_{SI} \right| = c\quad(\lambda \rightarrow 0).\quad\quad(2.9)

The slowest error modes are the flat (:math:`\lambda \rightarrow 0`)
ones — exactly the modes that diffusion describes well. Adding the
diffusion correction gives

.. math:: \omega_{DSA}(\lambda) = cA - \frac{c\,(1 - cA)}{\lambda^{2}/3 + 1 - c},\quad\quad A = \frac{\arctan\lambda}{\lambda},\quad\quad\rho_{DSA} = \sup_{\lambda}\left| \omega_{DSA} \right| \leq 0.2247\, c,\quad\quad(2.10)

which we evaluated numerically:
:math:`\rho_{DSA} = 0.0958,\ 0.1664,\ 0.1939,\ 0.2214,\ 0.2243` for
:math:`c = 0.5,\ 0.8,\ 0.9,\ 0.99,\ 0.999`, approaching the bound
:math:`0.22467c` as :math:`c \rightarrow 1` (where Eq. 2.10 reduces to
:math:`A - 3(1 - A)/\lambda^{2}`). These eigenvalues of the iteration
operator are the theory against which the measured spectral radii of
Section 2.6 are compared.

2.2.5 Collision probabilities
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Dividing the slab into regions with flat emission density :math:`q_{i}`,
Eq. (0.3) becomes
:math:`\Sigma_{t}V_{j}\phi_{j} = \sum_{i}^{}P_{ij}V_{i}q_{i}`, where
:math:`P_{ij}` is the probability that a neutron born uniformly and
isotropically in region :math:`i` suffers its next collision in region
:math:`j` [1, Secs. 5-3, 5-6]. For equal optical thicknesses
:math:`\tau` and a gap of optical thickness :math:`t` between the
regions,

.. math:: P_{ii} = 1 - \frac{1}{\tau}\left\lbrack \frac{1}{2} - E_{3}(\tau) \right\rbrack,\quad\quad P_{ij} = \frac{1}{2\tau}\left\lbrack E_{3}(t) - 2E_{3}(t + \tau) + E_{3}(t + 2\tau) \right\rbrack,\quad\quad(2.11)

with :math:`E_{3}` the exponential integral (DLMF 8.19 [9]). The
:math:`k`-eigenvalue follows from the dense generalised eigenproblem
:math:`\left( \Sigma_{t}I - \Sigma_{s}P^{T} \right)\phi = \frac{1}{k}\nu\Sigma_{f}P^{T}\phi`.

2.2.6 Transport eigenfunctions (Case’s method)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The source-free, one-group slab equation with isotropic scattering
:math:`c < 1` has separable solutions
:math:`\psi = \phi_{\nu}(\mu)e^{- x/\nu}` [1, Sec. 3-2]. The discrete
pair :math:`\pm \nu_{0}` satisfies

.. math:: 1 = c\,\nu_{0}\tanh^{- 1}\left( \frac{1}{\nu_{0}} \right),\quad\quad\phi_{\nu_{0}}(\mu) = \frac{c\nu_{0}}{2\left( \nu_{0} - \mu \right)},\quad\quad(2.12)

while a continuum of singular eigenfunctions :math:`\nu \in ( - 1,1)`
describes the boundary layers. Far from boundaries only
:math:`e^{- x/\nu_{0}}` survives: :math:`1/\nu_{0}` is the exact
*transport* inverse diffusion length. Comparing it with diffusion
theory, :math:`\kappa = \sqrt{3(1 - c)}\,\Sigma_{t}`, shows when
diffusion is accurate:

+-------------------------+-----------+-----------+-----------+-----------+
| :math:`c`               | **0.3**   | **0.5**   | **0.9**   | **0.99**  |
+=========================+===========+===========+===========+===========+
| :math:`\nu_{0}`         | 1.002593  | 1.044382  | 1.903205  | 5.796729  |
| (transport)             |           |           |           |           |
+-------------------------+-----------+-----------+-----------+-----------+
| :math:`1/\nu_{0}`       | 0.9974    | 0.9575    | 0.5254    | 0.17251   |
+-------------------------+-----------+-----------+-----------+-----------+
| diffusion               | 1.4491    | 1.2247    | 0.5477    | 0.17321   |
| :math:`\sqrt{3(1 - c)}` |           |           |           |           |
+-------------------------+-----------+-----------+-----------+-----------+

*Table 2.1 — The discrete eigenvalue of the transport operator against
its diffusion estimate (computed by root finding on Eq. 2.12).*
Diffusion is excellent for weak absorption (:math:`c \rightarrow 1`) and
fails by 45% for strong absorbers.

2.2.7 Hydrogen as a matrix eigenproblem
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With :math:`r_{i} = ih`, the three-point formula
:math:`u''_{i} \approx \left( u_{i + 1} - 2u_{i} + u_{i - 1} \right)/h^{2}`
turns (0.4) into a symmetric tridiagonal eigenproblem

.. math:: \mathbf{Hu} = E\mathbf{u},\quad\quad H_{ii} = \frac{1}{h^{2}} + \frac{l(l + 1)}{2r_{i}^{2}} - \frac{1}{r_{i}},\quad\quad H_{i,i \pm 1} = - \frac{1}{2h^{2}},\quad\quad(2.13)

with truncation error :math:`O\left( h^{2} \right)`. Because
:math:`\mathbf{H}` is real symmetric, its eigenvectors are exactly
orthogonal in the discrete inner product :math:`h\sum_{i}^{}u_{i}v_{i}`
— the discrete image of [5, Eq. 4.90]. The Numerov alternative, of order
:math:`h^{4}`, is in Appendix B.

.. _c-numerical-schemes-1:

2.3 (c) Numerical schemes
-------------------------

- :math:`S_{N}` **solver** — flowchart in Section 2.1: quadrature by
  Newton iteration on the recurrence (2.2); sweeps (2.8) in the
  direction of travel; reflective condition at :math:`x = 0` imposed by
  sweeping :math:`\mu < 0` first and reflecting the exiting flux; inner
  iterations to :math:`10^{- 11}`, outer power iterations until
  :math:`|\Delta k| < 10^{- 10}`; optional DSA with a cell-centred
  diffusion correction and Marshak boundaries (tridiagonal Thomas
  solve).
- **Beam problems** use a *first-collision source*: the uncollided flux
  :math:`e^{- \Sigma_{t}x}` is computed analytically and only the
  collided flux is solved by :math:`S_{N}`, so the delta-function in
  angle of the incident beam never meets the quadrature.
- **Diffusion solver** — finite volumes in slab or sphere
  (:math:`A_{i + 1/2} = r^{m}`,
  :math:`V_{i} = \Delta\left( r^{m + 1} \right)/(m + 1)`), Marshak
  boundary, power iteration with a tridiagonal solve per outer; exact
  model eigenvalue from bisection on (2.5).
- **Collision probability** (Python only, illustrative) — matrix (2.11)
  and a dense eigen-solve.
- **Hydrogen** — matrix (2.13); eigenvalues by Sturm-sequence bisection,
  eigenvectors by inverse iteration (Fortran) or LAPACK’s tridiagonal
  solver (Python).

.. figure:: media/rId91.png
   :width: 2.8in

   Finite-difference hydrogen eigen-solver (fd_hydrogen.py /    fd_hydrogen.f90).

.. _d-codes-python-3-and-fortran-90-1:

2.4 (d) Codes — Python 3 and Fortran 90
---------------------------------------

+---------------+----------------+-----------------+---------------------+
| **Program**   | **Python**     | **Fortran 90**  | **Cross-check**     |
+===============+================+=================+=====================+
| :math:`S_{N}` | sn_slab.py     | sn_slab.f90     | all printed digits  |
| slab:         |                |                 | equal (:math:`k` to |
| ``keff``,     |                |                 | 8 decimals, flux    |
| ``beam``,     |                |                 | ratios to 7 digits, |
| ``fixed``     |                |                 | identical iteration |
| (SI/DSA)      |                |                 | counts)             |
| modes; GL and |                |                 |                     |
| double-Gauss  |                |                 |                     |
+---------------+----------------+-----------------+---------------------+
| Diffusion     | diff1d.py      | diff1d.f90      | :math:`k` equal to  |
| slab/sphere   |                |                 | 8 digits for all    |
|               |                |                 | four benchmarks     |
+---------------+----------------+-----------------+---------------------+
| Hydrogen FD   | fd_hydrogen.py | fd_hydrogen.f90 | eigenvalues and     |
|               |                |                 | norms equal to 8–10 |
|               |                |                 | digits;             |
|               |                |                 | orthogonality       |
|               |                |                 | :math:`< 10^{- 13}` |
|               |                |                 | in both             |
+---------------+----------------+-----------------+---------------------+
| Numerov       | numerov_h.py   | numerov_h.f90   | eigenvalues equal   |
| (Appendix B)  |                |                 | to 10 digits        |
+---------------+----------------+-----------------+---------------------+
| Collision     | cp_slab.py     | —               | against             |
| probability   |                |                 | :math:`S_{N}` and   |
|               |                |                 | the exact :math:`k` |
+---------------+----------------+-----------------+---------------------+

**The sweep kernel** (Fortran; the Python is identical):

::

   do m = N/2 + 1, N                     ! mu > 0, left -> right
      am = mu(m) ; c2 = 2.0_dp*am/dx
      pin = 0.0_dp
      if (reflect) pin = psl(N + 1 - m)  ! reflective BC at x = 0
      do i = 1, nx
         pc   = (q(i) + c2*pin)/(sig_t + c2)      ! Eq. (2.8)
         pout = 2.0_dp*pc - pin                   ! diamond closure
         phi(i) = phi(i) + w(m)*pc
         pin = pout
      end do
   end do

**Gauss–Legendre nodes** (Python): Newton iteration on :math:`P_{N}`
with the recurrence (2.2), checked against
``numpy.polynomial.legendre.leggauss`` to :math:`10^{- 16}`:

::

   for n in range(2, N + 1):
       p0, p1 = p1, ((2*n - 1)*x*p1 - (n - 1)*p0) / n     # DLMF 18.9.1
   dp = N * (x*p1 - p0) / (x*x - 1.0)
   x -= p1 / dp
   w = 2.0 / ((1.0 - x*x) * dp * dp)

A practical lesson from writing the Fortran versions: Fortran is
case-insensitive, so ``N`` (quadrature order) and ``n`` (loop index),
``B`` (buckling) and ``b`` (matrix diagonal), ``E`` and ``e`` all clash
— the compiler reported each conflict, and the variables were renamed.

.. _e-verification-1:

2.5 (e) Verification
--------------------

**Flux shape against the exact transport solution.** PUb-1-0-SL,
:math:`S_{32}` double-Gauss, 1600 cells, scalar flux ratios
:math:`\phi(r)/\phi(0)` against the exact values of Sood et al. [7,
problem 6; VERIFY table number]:

+-------------------+-----------+-----------+-----------+-----------+
| :math:`r/r_{c}`   | **0.25**  | **0.50**  | **0.75**  | **1.00**  |
+===================+===========+===========+===========+===========+
| exact [7]         | 0.9701734 | 0.8810540 | 0.7318131 | 0.4902592 |
+-------------------+-----------+-----------+-----------+-----------+
| :math:`S_{32}`-DG | 0.9701733 | 0.8810543 | 0.7318105 | 0.4902579 |
| (ours)            |           |           |           |           |
+-------------------+-----------+-----------+-----------+-----------+

*Table 2.2 — Agreement to 6–7 significant figures.*

**Eigenvalue — all methods on the four benchmarks.**

+-------------+-----------+------------------------+-----------+-------------+--------------+
| **Problem** | **exact** | :math:`S_{32}`\ **-DG, | **CP, 400 | **Monte     | **Diffusion, |
|             |           | 1600 cells**           | regions** | Carlo       | 800 cells**  |
|             |           |                        |           | (Table      |              |
|             |           |                        |           | 1.1)**      |              |
+=============+===========+========================+===========+=============+==============+
| PUb-1-0-SL  | 1         | 0.99999998             | 0.9999979 | 0.99919(32) | 0.88912      |
+-------------+-----------+------------------------+-----------+-------------+--------------+
| PUb-1-0-SP  | 1         | —                      | —         | 1.00042(37) | 0.94499      |
+-------------+-----------+------------------------+-----------+-------------+--------------+
| Ua-1-0-SL   | 1         | 1.00000006             | 0.9999970 | 0.99976(35) | 0.90722      |
+-------------+-----------+------------------------+-----------+-------------+--------------+
| Ua-1-0-SP   | 1         | —                      | —         | 1.00001(36) | 0.95192      |
+-------------+-----------+------------------------+-----------+-------------+--------------+

*Table 2.3 — Transport methods reproduce* :math:`k = 1`\ *; diffusion
theory is wrong by 5–11% in these small (1.5–5 mean-free-path) systems.*
(Our :math:`S_{N}` code is slab-only; curvilinear :math:`S_{N}` requires
the angular-redistribution term of [1, Sec. 4-4] and is set as Exercise
2.8.)

**Hydrogen** (FD, :math:`R_{\max} = 60`, :math:`N = 2000`,
:math:`h = 0.030`): :math:`E_{1} = - 0.49988766` (error
:math:`1.1 \times 10^{- 4}`), :math:`E_{2} = - 0.12499298`,
:math:`E_{3} = - 0.05555417`; norms :math:`1.0000000000`; largest
off-diagonal overlap :math:`6 \times 10^{- 14}` (Fortran) and
:math:`7 \times 10^{- 17}` (Python);
:math:`\parallel u_{n0} - u_{n0}^{exact} \parallel_{2} \approx 10^{- 4}`
for :math:`n \leq 3`.

.. figure:: media/rId96.png
   :width: 5.36667in

   Left: observed second-order convergence of the FD hydrogen    eigenvalues; right: FD eigenfunctions against the exact Laguerre    solutions (Eq. 0.5).

2.6 (f) Normalisation, orthogonality, eigen-structure, error and convergence
----------------------------------------------------------------------------

**Normalisation.** In a :math:`k`-problem the eigenfunction is defined
up to a constant; our codes normalise the power iteration by the total
fission source and report shapes as :math:`\phi(r)/\phi(0)`. In the
hydrogen problem the discrete eigenvectors are normalised to
:math:`h\sum u_{i}^{2} = 1`, the trapezoidal image of
:math:`\int u^{2}dr = 1`.

**Orthogonality.** The discrete diffusion operator in slab geometry is
symmetric, so its eigenvectors are orthogonal; the hydrogen matrix
(2.13) is symmetric, and we measure
:math:`\max_{i \neq j}\left| \langle u_{i} \right|u_{j}\rangle| = 6 \times 10^{- 14}`.
The transport operator is *not* self-adjoint: its eigenfunctions are
orthogonal only to the eigenfunctions of the adjoint operator, the
bi-orthogonality that underlies perturbation theory [1, Sec. 1-6].

**Eigen-spectrum and dominance ratio.** For a Ua slab six times the
critical half-thickness the first three diffusion eigenvalues are
:math:`k_{0} = 2.0705`, :math:`k_{1} = 1.2562`, :math:`k_{2} = 0.6937`
(dominance ratio 0.607), with eigenfunctions :math:`\cos B_{n}x` (figure
below). For the critical Ua slab itself the collision-probability
spectrum gives :math:`k_{1}/k_{0} = 0.412`: the power iteration gains a
factor 2.4 per outer iteration.

.. figure:: media/rId100.png
   :width: 5.36667in

   Left: second-order convergence of the finite-volume diffusion    eigenvalue to the exact diffusion eigenvalue; right: the first three    diffusion eigenfunctions of a large Ua slab.

**Angular convergence.** With Gauss–Legendre quadrature the :math:`k`
error of PUb-1-0-SL falls only as :math:`N^{- 2.10}` — the
vacuum-boundary discontinuity at :math:`\mu = 0`. Double-Gauss
quadrature reaches :math:`5 \times 10^{- 7}` at :math:`S_{8}` and
:math:`2 \times 10^{- 8}` at :math:`S_{16}`, below which the spatial
error of 1600 cells dominates. Gauss–Legendre :math:`S_{128}` is less
accurate than double-Gauss :math:`S_{16}`.

.. figure:: media/rId103.png
   :width: 3.61667in

   Angular convergence: full-range versus half-range (double-Gauss)    quadrature.

**Spatial convergence.** For Ua-1-0-SL with :math:`S_{16}` double-Gauss,
the observed order from three successive meshes,
:math:`p = \log_{2}\frac{k_{h} - k_{h/2}}{k_{h/2} - k_{h/4}}`, is
**1.995, 2.000, 2.000, 1.999, 2.002** for :math:`h` from 0.57 to 0.009
cm, against the theoretical order 2 of diamond difference. Richardson
extrapolation gives :math:`k = 1.00000075`; the remaining
:math:`7.5 \times 10^{- 7}` is the angular error of :math:`S_{16}`.

.. figure:: media/rId106.png
   :width: 3.61667in

   Spatial convergence of diamond difference: observed order 2.00.

**Diffusion** converges as :math:`h^{- 2.000}` to its own exact
eigenvalue (0.9072213 for Ua-1-0-SL, :math:`B = 0.336947`
cm\ :math:`^{- 1}`). The convergence is to the *wrong* answer, 9% below
the transport value: a perfect illustration of **verification** (solving
the equations right) against **validation** (solving the right
equations).

**Hydrogen** finite differences converge with observed order **1.999**
(theory 2); Numerov with **3.997** (theory 4, Appendix B).

**Iterative convergence: theory against measurement.** For a 200
mean-free-path slab (:math:`S_{8}`, :math:`\Delta x = 0.1` mfp) the
measured spectral radius of source iteration equals :math:`c` to four
digits (0.5000, 0.8000, …, 0.9989), as predicted by Eq. (2.9). With DSA
the measured radii (0.079, 0.141, 0.168, 0.181, 0.193, 0.197) lie
slightly below the infinite-medium prediction of Eq. (2.10) — finite
slab and vacuum boundaries damp the worst modes — and the iteration
count drops from 10 876 to 10 at :math:`c = 0.999`.

.. figure:: media/rId109.png
   :width: 5.36667in

   Source iteration and DSA: measured spectral radii and iteration    counts against Fourier theory, Eqs. (2.9)–(2.10).

**Error estimate for an iteration.** If successive iterates differ by
:math:`\delta^{\ell}` and the spectral radius is :math:`\rho`, the
remaining error is about :math:`\delta^{\ell}\rho/(1 - \rho)`. At
:math:`c = 0.999` a stopping test :math:`\delta < 10^{- 8}` leaves an
error of :math:`\approx 10^{- 5}` — false convergence, unless
:math:`\rho` is monitored.

.. _g-known-faults-and-pitfalls-with-demonstrations-1:

2.7 (g) Known faults and pitfalls — with demonstrations
-------------------------------------------------------

**Pitfall 1 — full-range quadrature at vacuum boundaries.** Demonstrated
above: Gauss–Legendre :math:`S_{128}` is worse than double-Gauss
:math:`S_{16}` in a thin slab. Use half-range sets for slabs with free
surfaces.

**Pitfall 2 — negative fluxes from diamond difference.** For a
source-free cell the DD transmission factor turns negative for
:math:`\tau > 2\mu` (figure). In a deep-penetration shield with coarse
cells, negative angular — and occasionally scalar — fluxes appear and
can even drive the iteration unstable. Remedies: refine the mesh near
grazing directions, use the set-to-zero fix-up (implemented as an option
in sn_slab.py; it conserves particles but is non-linear and loses
second-order accuracy) or switch to linear-discontinuous or
step-characteristic schemes [1, Sec. 3-3].

.. figure:: media/rId113.png
   :width: 3.61667in

   Pitfall: the diamond-difference transmission factor becomes negative    in optically thick cells.

**Pitfall 3 — ray effects** [12], [1, Sec. 4-6]. A small isotropic
source in a 20 cm × 20 cm pure absorber (:math:`\Sigma = 0.05`
cm\ :math:`^{- 1}`), computed with a 2-D :math:`S_{N}` sweep (Python,
illustrative): with 32 directions the flux on a circle of radius 7 cm,
which should be constant, varies between 0 and 3.9 times its mean, and
the coarse quadrature even produces negative DD values; 192 directions
reduce but do not remove the ripple. Ray effects are worst for localised
sources in weakly scattering media — exactly the Cf-252 detector problem
of Chapter 7. Remedies: higher order, rotated or randomised quadratures,
a first-collision source computed by ray tracing (our beam solver), or
Monte Carlo.

.. figure:: media/rId116.png
   :width: 5.71667in

   Pitfall: ray effects in 2-D :math:`S_{N}` (log₁₀ scalar flux and flux    on a circle).

**Pitfall 4 — an inconsistent acceleration can diverge.** Our DSA uses a
cell-centred diffusion discretisation that is *not* consistent with
diamond difference. At :math:`c = 0.999` it works for thin cells (ρ =
0.197 at :math:`\Delta x = 0.1` mfp; 0.109 at 0.5 mfp), degrades at 1
mfp (ρ = 0.73) and **diverges** for :math:`\Delta x \geq 2` mfp. A
diffusion equation derived consistently from the transport
discretisation (Alcouffe’s scheme; the analysis of Adams and Larsen [8];
the P1SA scheme of Voloschenko for weighted nodal schemes [10]) is
unconditionally stable.

**Pitfall 5 — diffusion theory in small or heterogeneous systems.**
Table 2.3: errors of 5–11% in :math:`k` for 1.5–5 mfp bodies; Table 2.1:
the decay length is 45% wrong for strong absorbers. Diffusion also fails
near sources, voids and control rods.

**Pitfall 6 — the computational box (hydrogen).** The FD eigenvalues of
hydrogen depend on :math:`R_{\max}`:

+------------------+---------------+---------------+---------------+---------------+
| :math:`R_{\max}` | :math:`E_{1}` | :math:`E_{2}` | :math:`E_{3}` | :math:`E_{4}` |
| **(bohr)**       |               |               |               |               |
+==================+===============+===============+===============+===============+
| 10               | −0.49995      | −0.11280      | +0.0914       | +0.4051       |
+------------------+---------------+---------------+---------------+---------------+
| 20               | −0.49995      | −0.124984     | −0.049917     | +0.016713     |
+------------------+---------------+---------------+---------------+---------------+
| 40               | −0.49995      | −0.124997     | −0.055554     | −0.030552     |
+------------------+---------------+---------------+---------------+---------------+
| 80               | −0.49995      | −0.124997     | −0.0555549    | −0.0312498    |
+------------------+---------------+---------------+---------------+---------------+
| exact            | −0.5          | −0.125        | −0.0555556    | −0.03125      |
+------------------+---------------+---------------+---------------+---------------+

*Table 2.4 — Box-size pitfall,* :math:`h = 0.02`\ *.* A box smaller than
a few times :math:`\langle r\rangle_{n} = \frac{3}{2}n^{2}` turns bound
states into spurious positive “particle-in-a-box” levels. The same error
appears in reactor problems when a reflector or a void region is
truncated too close to the core.

**Pitfall 7 — false convergence of slow iterations**: see the error
estimate at the end of Section 2.6.

**Key points to remember.** (1) Diffusion is cheap but fails in small
systems and near boundaries (5–11% error in :math:`k` here). (2)
:math:`S_{N}` = solve along fixed directions; diamond difference is
second order but can give negative fluxes. (3) Use half-range
(double-Gauss) quadrature in slabs with free surfaces. (4) Source
iteration converges like :math:`c^{n}` — painfully slowly for
:math:`c \rightarrow 1`; DSA fixes it. (5) Ray effects appear when few
directions meet a small source. (6) Converging to *a* number is not
converging to the *right* number: check the model too.

.. _h-exercises-solutions-in-appendix-a-1:

2.8 (h) Exercises (solutions in Appendix A)
-------------------------------------------

**2.1** Derive the :math:`P_{1}` equations from (2.3) and show that the
Marshak boundary condition :math:`\phi/2 + D\phi' = 0` at the right face
corresponds to zero incoming partial current,
:math:`J^{-} = \phi/4 - J/2 = 0`.

**2.2** Show from the generating function (2.1) that
:math:`P_{l}(1) = 1` and :math:`P_{l}( - \mu) = ( - 1)^{l}P_{l}(\mu)`,
and derive the recurrence (2.2).

**2.3** Prove that an :math:`N`-point Gauss rule integrates polynomials
of degree :math:`2N - 1` exactly. Why does a double-Gauss rule of the
same total order integrate :math:`\int_{0}^{1}\mu\psi\, d\mu` exactly
when :math:`\psi` is a polynomial on each half-range?

**2.4** Derive the diamond-difference transmission factor
:math:`(1 - \tau/2\mu)/(1 + \tau/2\mu)` and show that it is the (1,1)
Padé approximant of :math:`e^{- \tau/\mu}`. What is the
step-characteristic factor?

**2.5** Derive Eq. (2.9) for source iteration. Then derive Eq. (2.10)
for DSA and find :math:`\lambda` at which
:math:`\left| \omega_{DSA} \right|` is largest.

**2.6** Solve Eq. (2.12) for :math:`c = 0.8` and compare
:math:`1/\nu_{0}` with the diffusion value. Explain why the two agree as
:math:`c \rightarrow 1`.

**2.7** For the one-group Ua slab, find the critical half-thickness
predicted by diffusion theory with (a) the Marshak condition and (b) the
extrapolation distance :math:`0.7104\lambda_{tr}`. Compare with the
exact 2.872934 cm.

**2.8** Write the one-dimensional spherical :math:`S_{N}` equation
including the angular-redistribution term
:math:`\frac{1 - \mu^{2}}{r}\partial_{\mu}\psi`, and outline how the
weighted-diamond scheme in angle starts the sweep at :math:`\mu = - 1`.

References for Chapter 2
------------------------

[1] Lewis & Miller (1984), Secs. 1-6; 2-2, 2-4; 3-2; 3-3 (Eqs. 3-36 to
3-44, pp. 128–129); 3-5; 4-4; 4-6; Ch. 5 (Secs. 5-2, 5-3, 5-6); Ch. 6.
[3] Duderstadt & Hamilton (1976), Ch. 5 §IV and pp. 188–200 (iterative
solution, nodal methods), Eq. 5-14 (extrapolation length), Eq. 4-180.
[5] Griffiths (1995), Eq. 4.90. [7] Sood, Forster & Parsons (2003),
problems 6 (with flux ratios), 8, 12, 14. [8] Adams & Larsen (2002),
Secs. 2–3. [9] NIST DLMF §§3.5, 8.19, 18.2, 18.9.1, 18.12.11. [10]
Voloschenko (2011). [12] Lathrop (1968).

Chapter 3 — Recurrence Relations in Both Methods
================================================

   **In simple words.** A *recurrence* is a rule that builds the next
   number from the previous ones: the next random number from the last
   one, the flux in the next cell from the flux in this cell, the next
   Legendre polynomial from the two before it, the next collision from
   the last collision. Both families of methods are full of them. A
   recurrence can be *stable* (small errors stay small) or *unstable*
   (small errors explode) — and the direction in which you run it
   decides which.

Almost every algorithm in these notes is, at its core, a **recurrence**:
a rule that produces the next number from the previous ones. Monte Carlo
is built on the recurrence of the random-number generator and on the
Neumann series of collisions; deterministic methods sweep cell by cell,
march in energy, and evaluate special functions by three-term
recurrences. Whether a recurrence is *stable* decides whether the result
is right. This chapter collects the recurrences of Chapters 1–2, adds
the ones they relied on silently, and tests the stability of each.

.. _a-theory-and-illustration-1:

3.1 (a) Theory and illustration
-------------------------------

**Linear recurrences and their solutions.** A first-order linear
recurrence :math:`y_{n + 1} = a_{n}y_{n} + b_{n}` propagates an error
:math:`\varepsilon_{n}` as
:math:`\varepsilon_{n + 1} = a_{n}\varepsilon_{n}`; it is stable if
:math:`\prod\left| a_{n} \right|` stays bounded. A three-term recurrence
:math:`y_{n + 1} + a_{n}y_{n} + b_{n}y_{n - 1} = 0` has two independent
solutions. If one of them, :math:`f_{n}`, satisfies
:math:`f_{n}/g_{n} \rightarrow 0` for every other solution
:math:`g_{n}`, then :math:`f_{n}` is the **minimal** solution and
:math:`g_{n}` **dominant**. Computing a minimal solution in the forward
direction is unstable: any rounding error excites the dominant solution,
which then swamps it. The cure is to recur in the direction in which the
wanted solution dominates — Miller’s backward algorithm or a continued
fraction [20].

**The recurrences used in these notes.**

+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+
| **Where**          | **Recurrence**                                                                      | **Family**   | **Stable direction**                  |
+====================+=====================================================================================+==============+=======================================+
| Random numbers     | :math:`x_{n + 1} = g\, x_{n}\ mod\ 2^{48}`                                          | MC           | exact integer arithmetic; skip-ahead  |
| (Ch. 1)            |                                                                                     |              | :math:`x_{n + k} = g^{k}x_{n}`        |
+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+
| Collision series   | collision density :math:`f_{n + 1} = c\, P^{T}f_{n}` (Neumann series)               | MC & det.    | converges if                          |
| (Ch. 1, 3)         |                                                                                     |              | :math:`\rho\left( cP^{T} \right) < 1` |
+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+
| Power iteration    | :math:`S^{(g + 1)} = \frac{1}{k}FL^{- 1}S^{(g)}`                                    | MC & det.    | converges at rate DR                  |
| (Chs. 1, 2, 5)     |                                                                                     |              |                                       |
+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+
| Diamond-difference | :math:`\psi_{i + 1/2} = \frac{1 - \tau/2\mu}{1 + \tau/2\mu}\psi_{i - 1/2} + \ldots` | det.         | always bounded; oscillates if         |
| sweep (Ch. 2)      |                                                                                     |              | :math:`\tau > 2\mu`                   |
+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+
| Legendre           | :math:`(l + 1)P_{l + 1} = (2l + 1)\mu P_{l} - lP_{l - 1}` (DLMF 18.9.1)             | det.         | forward, for                          |
| polynomials (Ch.   |                                                                                     |              | :math:`\mu \in \lbrack - 1,1\rbrack`  |
| 2)                 |                                                                                     |              |                                       |
+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+
| Laguerre           | DLMF 18.9.13                                                                        | det.         | forward                               |
| polynomials        |                                                                                     |              |                                       |
| (hydrogen)         |                                                                                     |              |                                       |
+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+
| Exponential        | :math:`E_{n + 1}(x) = \frac{1}{n}\left\lbrack e^{- x} - xE_{n}(x) \right\rbrack`    | det.         | forward; backward unstable for        |
| integrals (CP, Ch. | (DLMF 8.19.12)                                                                      |              | :math:`n > x`                         |
| 2)                 |                                                                                     |              |                                       |
+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+
| Thomas algorithm,  | :math:`c'_{i} = c_{i}/\left( b_{i} - a_{i}c'_{i - 1} \right)`;                      | det.         | stable for diagonally dominant /      |
| Sturm sequence     | :math:`q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}`                    |              | symmetric matrices                    |
| (Ch. 2)            |                                                                                     |              |                                       |
+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+
| Numerov (App. B)   | three-term recurrence for :math:`u_{i + 1}`                                         | det.         | outward for growing, inward for       |
|                    |                                                                                     |              | decaying solutions                    |
+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+
| Slowing down in    | :math:`F_{i}` from :math:`F_{k < i}`                                                | det.         | marching downward in energy           |
| energy (Ch. 4)     |                                                                                     |              |                                       |
+--------------------+-------------------------------------------------------------------------------------+--------------+---------------------------------------+

**The Neumann series: the recurrence that connects the two families.**
Write the emission density after the :math:`n`-th collision as
:math:`e_{n}`. Between collisions, neutrons stream and collide; with the
collision-probability matrix :math:`P` of Chapter 2 [1, Sec. 5-3],

.. math:: f_{n + 1} = c\, P^{T}f_{n},\quad\quad T_{n} = \sum_{i}^{}c\, f_{n,i}\, P_{i \rightarrow R},\quad\quad\phi = \sum_{n = 0}^{\infty}\phi_{n}.\quad\quad(3.1)

Monte Carlo samples the terms of this series one history at a time — a
neutron that has made :math:`n` collisions contributes to term :math:`n`
— while the deterministic method sums the same terms by matrix–vector
recurrence. Counting the collisions of each transmitted Monte Carlo
neutron gives the individual terms :math:`T_{n}` and allows a
term-by-term comparison of the two families (Section 3.5).

3.2 (b) Analytical schemes
--------------------------

**Skip-ahead for the generator.** Because
:math:`x_{n} = g^{n}x_{0}\ mod\ 2^{48}`, the state :math:`k` steps ahead
is

.. math:: x_{n + k} = \left( g^{k}\ mod\ 2^{48} \right)\, x_{n}\ mod\ 2^{48},\quad\quad g^{k}\ \text{by repeated squaring:}\ g^{k} = \prod_{j:\, k_{j} = 1}^{}g^{2^{j}},\quad\quad(3.2)

which costs :math:`O\left( \log_{2}k \right)` multiplications. It gives
every replica, batch or parallel process its own non-overlapping stream
— the basis of reproducible parallel Monte Carlo.

**Stability of the** :math:`E_{n}` **recurrence.** From
:math:`E_{n + 1} = \left( e^{- x} - xE_{n} \right)/n`, a perturbation
:math:`\varepsilon_{n}` propagates forward as
:math:`\varepsilon_{n + 1} = - \frac{x}{n}\varepsilon_{n}` and backward
(:math:`E_{n} = \left( e^{- x} - nE_{n + 1} \right)/x`) as
:math:`\varepsilon_{n} = - \frac{n}{x}\varepsilon_{n + 1}`. Forward,
errors are damped whenever :math:`n > x`; backward, they are amplified
by :math:`\prod n/x`, which for :math:`x = 0.5` and :math:`n` from 30
down to 1 is :math:`30!/{0.5}^{29} \approx 1.4 \times 10^{41}` in the
worst case. The rule — recur in the direction in which the error
multiplier is below one — is the content of Gautschi’s theory of minimal
solutions [20].

**Legendre series and the generating function.** The partial sums
:math:`\sum_{l \leq L}^{}P_{l}(\mu)t^{l}` converge to
:math:`\left( 1 - 2\mu t + t^{2} \right)^{- 1/2}` geometrically, like
:math:`t^{L}` (for :math:`|\mu| < 1`); comparing them with the closed
form (2.1) is an independent check of the recurrence that does not need
any tabulated value.

**Neumann recurrence and its eigenvalue.** By the Perron–Frobenius
theorem the non-negative matrix :math:`cP^{T}` has a dominant eigenvalue
:math:`\rho` with a positive eigenvector. For large :math:`n`,
:math:`f_{n} \propto \rho^{n}` and therefore

.. math:: \frac{T_{n + 1}}{T_{n}}\  \rightarrow \ \rho\left( cP^{T} \right),\quad\quad\sum_{n > N}^{}T_{n} \approx T_{N}\frac{\rho}{1 - \rho}.\quad\quad(3.3)

The ratio of successive collision orders is an *eigenvalue* of the
recurrence, and :math:`\rho < 1` is the condition for the series — and
for source iteration, which sums it — to converge (compare
:math:`\rho_{SI} = c` in an infinite medium, Eq. 2.9).

.. _c-numerical-schemes-2:

3.3 (c) Numerical schemes
-------------------------

1. **Legendre check:** forward recurrence to :math:`L`, partial
   generating-function sum, comparison with
   :math:`\left( 1 - 2\mu t + t^{2} \right)^{- 1/2}`.
2. :math:`E_{n}`\ **:** :math:`E_{1}` by its power series
   (:math:`x \leq 1`) or a continued fraction evaluated with the
   modified Lentz algorithm (:math:`x > 1`); forward recurrence to
   :math:`E_{30}`; backward recurrence from a value perturbed by
   :math:`10^{- 10}`.
3. **Skip-ahead:** square-and-multiply with the 24-bit-split modular
   product of Chapter 1, checked against :math:`k` single steps.
4. **Neumann series:** Monte Carlo (beam on a slab, collision counter
   per history) and the collision-probability recurrence (3.1) with 200
   flat-source regions and the escape probability
   :math:`P_{i \rightarrow R} = \left\lbrack E_{3}\left( t_{i} \right) - E_{3}\left( t_{i} + \tau \right) \right\rbrack/(2\tau)`.

.. _d-codes-python-3-and-fortran-90-2:

3.4 (d) Codes — Python 3 and Fortran 90
---------------------------------------

``rec_demo.py`` and ``rec_demo.f90`` (Appendix C) implement the four
modes ``legendre``, ``expint``, ``skip``, ``neumann``. The Fortran
version shares ``rng_mod.f90`` with Chapter 1. The skip-ahead kernel:

::

   function skip_ahead(x0, kin) result(xk)        ! x_{n+k} = g^k x_n mod 2^48
     integer(i8), intent(in) :: x0, kin
     integer(i8) :: xk, gk, base, kq
     gk = 1_i8 ; base = G ; kq = kin
     do while (kq > 0)
        if (mod(kq, 2_i8) == 1) gk = mulmod48(gk, base)
        base = mulmod48(base, base) ; kq = kq/2
     end do
     xk = mulmod48(gk, x0)
   end function skip_ahead

**Cross-check.** For every mode the two languages print identical
digits: e.g. the 200 000-history Neumann table, the :math:`E_{n}`
tables, and the skip-ahead result
:math:`x_{1000} = 78\, 021\, 279\, 959\, 517` and
:math:`x_{10^{12}} = 28\, 772\, 838\, 068\, 541`.

.. _e-verification-2:

3.5 (e) Verification
--------------------

**Legendre recurrence against its generating function**
(:math:`\mu = 0.7`, :math:`t = 0.5`):

+------------------------------------------------------------------------------------+-----------------------------+-----------------------------+-----------------------------+------------------------------+---------+
| :math:`L`                                                                          | **5**                       | **10**                      | **20**                      | **40**                       | **60**  |
+====================================================================================+=============================+=============================+=============================+==============================+=========+
| :math:`|\sum_{l \leq L}^{}P_{l}t^{l} - \left( 1 - 2\mu t + t^{2} \right)^{- 1/2}|` | :math:`8.8 \times 10^{- 4}` | :math:`1.5 \times 10^{- 4}` | :math:`6.0 \times 10^{- 8}` | :math:`2.4 \times 10^{- 14}` | 0       |
+------------------------------------------------------------------------------------+-----------------------------+-----------------------------+-----------------------------+------------------------------+---------+

**Exponential integrals.** The forward values agree with SciPy’s
``expn`` to 15–16 significant figures for :math:`x = 0.5`, 5 and 20 and
all :math:`n \leq 30`.

**Skip-ahead.** :math:`10^{6}` single steps take 0.30 s in Python; the
jump takes :math:`2 \times 10^{- 5}` s and gives the identical state.

**Neumann series — Monte Carlo against the collision-probability
recurrence** (:math:`T = 2` mfp, :math:`c = 0.9`, :math:`10^{6}`
histories, 200 regions):

+---------------+-------------+-------------+-------------+-------------+-------------+-------------+--------------+--------------+
| :math:`n`     | **0**       | **1**       | **2**       | **3**       | **4**       | **5**       | **8**        | **10**       |
+===============+=============+=============+=============+=============+=============+=============+==============+==============+
| MC            | 0.13477(34) | 0.05546(23) | 0.04400(21) | 0.03364(18) | 0.02480(16) | 0.01822(13) | 0.006732(82) | 0.003346(58) |
| :math:`T_{n}` |             |             |             |             |             |             |              |              |
+---------------+-------------+-------------+-------------+-------------+-------------+-------------+--------------+--------------+
| CP recurrence | 0.135335    | 0.055362    | 0.043786    | 0.033470    | 0.024916    | 0.018209    | 0.006697     | 0.003362     |
+---------------+-------------+-------------+-------------+-------------+-------------+-------------+--------------+--------------+

The two families agree term by term. (:math:`T_{0} = e^{- 2}` exactly in
the deterministic column.) The sum of the CP terms through
:math:`n = 40` is 0.356504, against the :math:`S_{256}` transmission
0.356501 of Chapter 6 — the Neumann series and the discrete-ordinates
solution are the same answer.

.. figure:: media/rId127.png
   :width: 5.54167in

   Left: transmission by collision order, Monte Carlo against the    deterministic recurrence; right: partial sums converging to the total    transmission.

3.6 (f) Normalisation, eigen-structure, error and convergence
-------------------------------------------------------------

**The eigenvalue of the Neumann recurrence.** The ratio
:math:`T_{n + 1}/T_{n}` at :math:`n = 39` is 0.704717, equal to the
dominant eigenvalue of :math:`cP^{T}`, :math:`\rho = 0.704717`, computed
independently by a dense eigen-solver. The series therefore converges
geometrically with ratio 0.70; the tail after 40 collisions is
:math:`\approx T_{40}\rho/(1 - \rho) \approx 2 \times 10^{- 7}`. In an
infinite medium :math:`\rho = c`; leakage lowers it — the same spectral
radius that governs source iteration.

**Error propagation in recurrences.** The figure below shows the
relative error of :math:`E_{n}(x)` computed forward (solid) and backward
from a value perturbed by :math:`10^{- 10}` (dashed). Forward is
accurate to :math:`10^{- 16}` at all three arguments. Backward at
:math:`x = 0.5` amplifies the :math:`10^{- 10}` start error to
:math:`10^{28}` at :math:`n = 1`; at :math:`x = 20` it is harmless
(:math:`< 10^{- 9}`), exactly as the multiplier :math:`n/x` predicts.

.. figure:: media/rId131.png
   :width: 3.85in

   Stability of the :math:`E_{n}` recurrence: the direction of recursion    decides the error.

**Normalisation.** In the Neumann comparison both columns are per
incident neutron; the Monte Carlo tally of order :math:`n` is a
Bernoulli score with variance :math:`T_{n}\left( 1 - T_{n} \right)/N`,
the error bars in the table.

.. _g-known-faults-and-pitfalls-with-demonstrations-2:

3.7 (g) Known faults and pitfalls — with demonstrations
-------------------------------------------------------

**Pitfall 1 — recurring in the wrong direction.** Demonstrated above:
backward recurrence for :math:`E_{n}(0.5)` loses all 16 digits and the
result is wrong by 28 orders of magnitude, with no warning. The same
happens to forward recurrence for Bessel functions :math:`J_{n}(x)` with
:math:`n > x` (use Miller’s backward algorithm) [20].

**Pitfall 2 — overlapping random-number streams.** Running replicas with
seeds 1, 2, 3, … of a multiplicative generator does *not* give
independent streams; and seeds that differ only by being made odd
collapse to the *same* stream — in our resonance study, seeds 1002 and
1003 produced identical results because the generator forces an even
seed to the next odd number. Use skip-ahead strides (Chapter 6 uses
:math:`10^{9}` numbers per replica).

**Pitfall 3 — a truncated series that looks converged.** Truncating the
Neumann series after 10 collisions gives :math:`\sum T_{n} = 0.3484`,
2.3% below the true 0.3565, although each term is accurate to six
digits. Estimate the tail with Eq. (3.3).

**Pitfall 4 — the recurrence is right, the input is wrong.** While
writing the Fortran code for Chapter 6, a reference value
``4.539992976248485e-05`` was passed on the command line into a
16-character buffer; Fortran silently truncated it to
``4.53999297624848``, i.e. 4.54, and every confidence interval “failed”.
Declare string buffers long enough and echo inputs.

**Key points to remember.** (1) Every algorithm in these notes is built
on recurrences: random numbers, sweeps, special functions, collisions,
energy marching. (2) Run a recurrence in the direction in which errors
shrink; the wrong direction can destroy all digits. (3) Skip-ahead jumps
the random-number recurrence by :math:`10^{12}` steps in 54
multiplications — independent streams for parallel runs. (4) The Neumann
series of collisions is the same mathematics in both families: Monte
Carlo samples it term by term, deterministic methods sum it by matrix
recurrence; its convergence ratio is an eigenvalue.

.. _h-exercises-solutions-in-appendix-a-2:

3.8 (h) Exercises (solutions in Appendix A)
-------------------------------------------

**3.1** Show that :math:`( - x)^{n}/n!` solves the homogeneous part of
the :math:`E_{n}` recurrence and use it to explain why forward
recurrence is stable for :math:`n > x`.

**3.2** Prove that the cost of skip-ahead by :math:`k` is at most
:math:`2\lceil\log_{2}k\rceil` modular multiplications. How many are
needed for :math:`k = 10^{12}`?

**3.3** Using Eq. (3.3), estimate how many collision orders must be
summed to obtain the :math:`T = 2`, :math:`c = 0.9` transmission to
:math:`10^{- 6}`.

**3.4** For an infinite medium, show that the Neumann series of the
scalar flux from a unit isotropic source is
:math:`\phi = \sum c^{n}/\Sigma_{t} = 1/\Sigma_{a}`.

**3.5** Derive the Sturm-sequence recurrence
:math:`q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}` from
Gaussian elimination of :math:`\mathbf{H} - \lambda\mathbf{I}` and
explain why the number of negative :math:`q_{i}` equals the number of
eigenvalues below :math:`\lambda`.

References for Chapter 3
------------------------

[1] Lewis & Miller (1984), Secs. 3-3, 5-3. [2] Kalos & Whitlock (2008),
Ch. 9. [9] NIST DLMF §§8.19.12, 18.9.1, 18.9.13, 18.12.11. [20] Gautschi
(1967).

Chapter 4 — Resonance Absorption and Self-Shielding by Both Methods
===================================================================

   **In simple words.** At certain energies U-238 swallows neutrons
   enormously strongly — these are *resonances*. A neutron slowing down
   in a reactor must pass these energies without being captured; the
   probability that it survives is the **resonance escape probability**
   :math:`p`. Because the resonance absorbs so strongly, the neutron
   population is *depleted* exactly where the absorber would act: the
   absorber shields itself (**self-shielding**). Heating the fuel
   broadens the resonance (Doppler effect), reduces the self-shielding
   and lowers :math:`p` — a natural safety feature of reactors.

Between about 1 eV and 10 keV the capture cross section of U-238
consists of sharp resonances whose peaks exceed the potential-scattering
cross section by three orders of magnitude. How many neutrons survive
slowing down through them — the **resonance escape probability**
:math:`p` of the four-factor formula — is one of the most important
numbers in thermal-reactor physics, and a perfect problem for comparing
the two families: Monte Carlo follows neutrons through the resonance
with continuous energy, while deterministic methods either solve the
slowing-down equation on a fine energy grid or use the classical narrow-
and wide-resonance approximations that underlie multigroup cross
sections [3, Ch. 8].

.. _a-theory-and-illustration-2:

4.1 (a) Theory and illustration
-------------------------------

**Slowing down in an infinite medium.** For elastic scattering on a
nucleus of mass number :math:`A`, a neutron of energy :math:`E'` emerges
uniformly distributed in :math:`\lbrack\alpha E',E'\rbrack`,
:math:`\alpha = (\frac{A - 1}{A + 1})^{2}` (:math:`\alpha = 0` for
hydrogen). The collision density :math:`F(E) = \Sigma_{t}\phi` then
satisfies [3, Eqs. 8-44, 8-99]

.. math:: F(E) = \sum_{j}^{}{\int_{E}^{E/\alpha_{j}}\frac{\Sigma_{s,j}(E')}{\Sigma_{t}(E')}}\,\frac{F(E')\, dE'}{\left( 1 - \alpha_{j} \right)E'} + S(E),\quad\quad p = 1 - \int\frac{\Sigma_{\gamma}(E)}{\Sigma_{t}(E)}F(E)\, dE.\quad\quad(4.1)

Without absorption and with hydrogen alone, :math:`F = S_{0}/E`: the
flux per unit lethargy is flat [3, Eqs. 8-12, 8-13]. A resonance
depresses the flux where the cross section is large — **energy
self-shielding** [3, Fig. 8-3]: the absorber partly hides itself from
the neutrons.

**The single-level Breit–Wigner resonance.** For an isolated s-wave
resonance at :math:`E_{0}` with neutron and radiative widths
:math:`\Gamma_{n}`, :math:`\Gamma_{\gamma}`
(:math:`\Gamma = \Gamma_{n} + \Gamma_{\gamma}`) [3, Eq. 8-70]:

.. math:: \sigma_{\gamma}(E) = \sigma_{0}\frac{\Gamma_{\gamma}}{\Gamma}\sqrt{\frac{E_{0}}{E}}\mspace{6mu}\psi(x,\xi),\quad\quad\sigma_{n,r}(E) = \sigma_{0}\frac{\Gamma_{n}}{\Gamma}\psi(x,\xi),\quad\quad x = \frac{2\left( E - E_{0} \right)}{\Gamma},\quad\quad(4.2)

.. math:: \psi(x,\xi) = \frac{\xi}{2\sqrt{\pi}}\int_{- \infty}^{\infty}\frac{\exp\left\lbrack - \xi^{2}(x - y)^{2}/4 \right\rbrack}{1 + y^{2}}\, dy,\quad\quad\xi = \frac{\Gamma}{\Delta},\quad\Delta = \sqrt{\frac{4E_{0}kT}{A}},\quad\quad(4.3)

with
:math:`\sigma_{0} = 2.6056 \times 10^{6}(\frac{A + 1}{A})^{2}\frac{g\Gamma_{n}}{E_{0}\Gamma}`
b (:math:`E` in eV). At :math:`T = 0`,
:math:`\psi = 1/\left( 1 + x^{2} \right)` (a Lorentzian); thermal motion
of the absorber nuclei broadens it into a Voigt profile — **Doppler
broadening** — lowering the peak but conserving the area. We use the
U-238 resonance at :math:`E_{0} = 6.674` eV with
:math:`\Gamma_{n} = 1.476` meV, :math:`\Gamma_{\gamma} = 23.0` meV,
potential scattering :math:`\sigma_{p} = 10.6` b [VERIFY these
parameters against an evaluated data file such as ENDF/B-VIII.0], giving
:math:`\sigma_{0} = 23\, 742` b. Resonance–potential interference is
neglected.

**The mixture.** One U-238 atom per :math:`N_{H}/N_{U}` hydrogen atoms;
the *dilution* :math:`\sigma_{d} = N_{H}\sigma_{H}/N_{U}` (barns per
absorber atom) measures how much moderator scattering accompanies each
absorber. Source: neutrons born at 50 eV; a neutron that slows below 4
eV has escaped.

.. _b-analytical-schemes-1:

4.2 (b) Analytical schemes
--------------------------

**Narrow resonance (NR).** If the resonance is narrow compared with the
energy lost in a collision with *any* nucleus, neutrons arrive from far
above it, where :math:`F \approx C/E`; Eq. (4.1) gives
:math:`\phi(E) \approx \frac{\sigma_{b}}{E\,\left( \sigma_{t}(E) \right)}`
with background :math:`\sigma_{b} = \sigma_{d} + \sigma_{p}` and [3,
Eqs. 8-100 to 8-104]

.. math:: p_{NR} = \exp\left\lbrack - \frac{I_{NR}}{\xi_{H}\sigma_{d} + \xi_{U}\sigma_{p}} \right\rbrack,\quad\quad I_{NR} = \int\frac{\sigma_{\gamma}\,\sigma_{b}}{\sigma_{\gamma} + \sigma_{n,r} + \sigma_{b}}\frac{dE}{E},\quad\quad\xi_{j} = 1 + \frac{\alpha_{j}\ln\alpha_{j}}{1 - \alpha_{j}}.\quad\quad(4.4)

**Wide resonance / narrow resonance infinite mass (WR, NRIM).** If the
resonance is wide compared with the energy lost in a collision with the
*absorber* (practical width
:math:`\gg \left( 1 - \alpha_{U} \right)E_{0} \approx 0.11` eV), the
absorber behaves as infinitely heavy: its scattering does not change the
energy, cancels from the balance, and [3, Eqs. 8-105 to 8-109]

.. math:: p_{WR} = \exp\left\lbrack - \frac{I_{WR}}{\xi_{H}\sigma_{d}} \right\rbrack,\quad\quad I_{WR} = \int\frac{\sigma_{\gamma}\,\sigma_{d}}{\sigma_{\gamma} + \sigma_{d}}\frac{dE}{E}.\quad\quad(4.5)

**Infinite dilution.** For :math:`\sigma_{d} \rightarrow \infty` both
approximations give the unshielded resonance integral
:math:`I_{\infty} = \int\sigma_{\gamma}\, dE/E \approx \frac{\pi\sigma_{0}\Gamma_{\gamma}}{2E_{0}}`
[3, Eqs. 8-72, 8-114], which is independent of temperature because
Doppler broadening conserves the area of :math:`\psi`.

**Self-shielded group cross section (Bondarenko).** The capture cross
section of a group :math:`g`, weighted with the NR flux, is

.. math:: \sigma_{\gamma,g}\left( \sigma_{0},T \right) = \frac{\int_{g}^{}\sigma_{\gamma}\phi_{NR}\, dE}{\int_{g}^{}\phi_{NR}\, dE},\quad\quad\phi_{NR} = \frac{1}{E\,\left\lbrack \sigma_{t}(E) + \sigma_{0} \right\rbrack};\quad\quad(4.6)

tabulated against the background :math:`\sigma_{0}` and :math:`T`, these
“Bondarenko tables” are how multigroup deterministic codes import
resonance self-shielding.

**Deterministic solution of Eq. (4.1).** On a logarithmic grid
:math:`E_{i} = E_{s}e^{- i\Delta u}` the integrals in (4.1) run only
over *higher* energies, so :math:`F_{i}` follows from
:math:`F_{0},\ldots,F_{i - 1}` plus the trapezoid half-weight of
:math:`F_{i}` itself:

.. math:: F_{i} = \frac{S_{1}\left( E_{i} \right) + \sum_{j}^{}\frac{1}{1 - \alpha_{j}}\left\lbrack C_{j}\left( E_{i - 1} \right) + \frac{1}{2}w_{i}g_{j}\left( E_{i - 1} \right) - C_{j}\left( E_{i}/\alpha_{j} \right) \right\rbrack}{1 - \frac{1}{2}w_{i}\sum_{j}^{}\frac{c_{j}\left( E_{i} \right)}{\left( 1 - \alpha_{j} \right)E_{i}}},\quad\quad g_{j} = \frac{c_{j}F}{E},\ C_{j}(E) = \int_{E}^{E_{s}}g_{j}\, dE',\quad\quad(4.7)

with :math:`c_{j} = \Sigma_{s,j}/\Sigma_{t}` and :math:`S_{1}` the
first-collision source from the 50 eV neutrons. Equation (4.7) is a
*recurrence in energy* (Chapter 3): no iteration is needed, because
neutrons only lose energy.

.. _c-numerical-schemes-3:

4.3 (c) Numerical schemes
-------------------------

.. figure:: media/rId141.png
   :width: 4.55in

   Monte Carlo and deterministic schemes for resonance absorption    (resonance.py / resonance.f90).

- **Cross-section table:** 25 001 points,
  :math:`\Delta u = 1.0 \times 10^{- 4}` (about 37 points across the
  resonance width); :math:`\psi` by the trapezoid rule with 4001 points
  over :math:`\pm 12/\xi`.
- **Monte Carlo:** analog collision-by-collision slowing down, one
  random number for the collision type and one for the outgoing energy.
- **Deterministic:** the recurrence (4.7), then
  :math:`p = 1 - \int\left( \sigma_{\gamma}/\sigma_{t} \right)F\, dE`.
- **NR, WR:** Eqs. (4.4)–(4.5) by the trapezoid rule in lethargy.

.. _d-codes-python-3-and-fortran-90-3:

4.4 (d) Codes — Python 3 and Fortran 90
---------------------------------------

``resonance.py`` / ``resonance.f90`` (Appendix C), arguments
:math:`\sigma_{d}` [b], :math:`T` [K], number of histories. Both build
the same table, run the three methods and print :math:`p`; e.g. for
:math:`\sigma_{d} = 100` b, :math:`T = 300` K, :math:`10^{5}` histories
both print :math:`p_{MC} = 0.91467 \pm 0.00088`,
:math:`p_{det} = 0.91537`, :math:`p_{NR} = 0.91373`,
:math:`p_{WR} = 0.91540`.

.. _e-verification-3:

4.5 (e) Verification
--------------------

**Convergence of the deterministic solution.** Halving and doubling the
energy grid changes :math:`p_{det}` by less than
:math:`2 \times 10^{- 6}` (12 501, 25 001 and 50 001 points: 0.967874,
0.967873, 0.967872 for :math:`\sigma_{d} = 1000` b, 300 K). It serves as
the reference.

**Monte Carlo against the reference** (:math:`10^{6}` histories,
Fortran):

+-----------+--------------------+-------------+-------------------+---------+---------+
| :math:`T` | :math:`\sigma_{d}` | **MC**      | **deterministic** | **NR**  | **WR**  |
| **(K)**   | **(b)**            |             |                   |         |         |
+===========+====================+=============+===================+=========+=========+
| 0         | 10                 | 0.77902(41) | 0.77904           | 0.70187 | 0.77887 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 0         | 100                | 0.91982(27) | 0.91953           | 0.91808 | 0.91955 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 0         | 1000               | 0.97401(16) | 0.97405           | 0.97455 | 0.97391 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 300       | 10                 | 0.77763(42) | 0.77770           | 0.69875 | 0.77755 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 300       | 30                 | 0.85844(35) | 0.85819           | 0.84062 | 0.85824 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 300       | 100                | 0.91562(28) | 0.91537           | 0.91373 | 0.91540 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 300       | 300                | 0.94683(22) | 0.94679           | 0.94755 | 0.94672 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 300       | 1000               | 0.96799(18) | 0.96787           | 0.96865 | 0.96774 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 300       | 3000               | 0.98093(14) | 0.98095           | 0.98135 | 0.98084 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 1000      | 10                 | 0.77440(42) | 0.77444           | 0.69130 | 0.77432 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 1000      | 100                | 0.90709(29) | 0.90676           | 0.90474 | 0.90679 |
+-----------+--------------------+-------------+-------------------+---------+---------+
| 1000      | 1000               | 0.96038(20) | 0.96032           | 0.96136 | 0.96023 |
+-----------+--------------------+-------------+-------------------+---------+---------+

*Table 4.1 — Resonance escape probability by four methods.* Monte Carlo
and the deterministic solution — two exact treatments of the same model
— agree within :math:`1.2\sigma` in all eighteen cases computed (twelve
shown).

**Area conservation.** The infinite-dilution resonance integral over
4–50 eV is 128.336, 128.343 and 128.361 b at 0, 300 and 1000 K: constant
to 0.02%, while the peak capture cross section falls from 22 309 b to 7
078 b and 4 301 b.

.. figure:: media/rId146.png
   :width: 3.61667in

   Doppler broadening of the 6.67 eV capture resonance.

.. _f-normalisation-eigen-structure-error-and-convergence-1:

4.6 (f) Normalisation, eigen-structure, error and convergence
-------------------------------------------------------------

**Normalisation.** All results are per source neutron; :math:`p` is a
probability, so the Monte Carlo score is Bernoulli and
:math:`\sigma = \sqrt{p(1 - p)/N}`.

**Self-shielding seen directly.** The deterministic collision density,
multiplied by :math:`E` and normalised above the resonance, shows the
flux depression: deep and wide at :math:`\sigma_{d} = 10` b, almost
absent at 1000 b.

.. figure:: media/rId150.png
   :width: 3.61667in

   Energy self-shielding: the collision density in the resonance at    three dilutions.

**Which approximation, when.** The figure and Table 4.1 reproduce the
textbook rule [3, Ch. 8 §II]. For the low-lying 6.67 eV resonance the
practical width at low dilution is far larger than the energy lost in a
collision with U-238, so **WR is accurate** (error ≤ 0.0002 in :math:`p`
at all dilutions here) while **NR is 10% wrong at**
:math:`\sigma_{d} = 10` **b**; NR becomes accurate only when dilution
makes the resonance effectively narrow. For high-lying, narrow
resonances the ranking reverses.

.. figure:: media/rId153.png
   :width: 3.73333in

   Absorption probability :math:`1 - p` against dilution at 300 K: Monte    Carlo, deterministic, NR and WR.

**Doppler coefficient.** Raising :math:`T` from 300 to 1000 K lowers
:math:`p` at every dilution (e.g. 0.91537 → 0.90676 at 100 b): the
broadened resonance is less self-shielded and absorbs more. This is the
physical origin of the prompt negative fuel-temperature coefficient [3,
Eq. 8-115].

**Bondarenko curves.** The NR-weighted group capture cross section (4–10
eV) rises from 3.8 b at :math:`\sigma_{0} = 1` b to 126–136 b at
:math:`10^{5}` b; at :math:`10^{5}` b the curve has not yet reached
infinite dilution (the 0 K peak, 22 300 b, is still a fifth of the
background), which is why the high-:math:`\sigma_{0}` values still
differ with temperature.

.. figure:: media/rId156.png
   :width: 3.61667in

   Bondarenko self-shielding curves for the 4–10 eV group at three    temperatures.

**Convergence.** Deterministic: second-order trapezoid in lethargy,
already converged to :math:`10^{- 6}`. Monte Carlo: :math:`N^{- 1/2}`,
:math:`\sigma(p) = 1.6`–:math:`4.2 \times 10^{- 4}` for :math:`10^{6}`
histories.

.. _g-known-faults-and-pitfalls-with-demonstrations-3:

4.7 (g) Known faults and pitfalls — with demonstrations
-------------------------------------------------------

**Pitfall 1 — the wrong resonance approximation.** NR at
:math:`\sigma_{d} = 10` b gives :math:`p = 0.699` instead of 0.778: an
8-point error in :math:`p`, i.e. a 36% error in the absorption
:math:`1 - p`. In a lattice calculation this would be a reactivity error
of several thousand pcm.

**Pitfall 2 — an energy grid that does not resolve the resonance.** The
deterministic method needs :math:`\Delta u \ll \Gamma/E_{0} = 0.0037`;
with Doppler broadening the line widens, with :math:`T = 0` it is
narrowest. A grid of a few hundred points would miss the peak entirely
and *underestimate* absorption at high dilution and *misplace* the
self-shielding at low dilution.

**Pitfall 3 — forgetting Doppler broadening.** Using 0 K cross sections
at 1000 K overestimates :math:`p` by up to 0.015 (σ_d = 300 b: 0.95252
vs 0.93717; at 100 b, 0.91953 vs 0.90676) and removes the negative
temperature feedback.

**Pitfall 4 — interference and overlapping resonances.** Our model
neglects resonance–potential interference and treats one isolated
resonance; real U-238 has hundreds of resonances that shadow one
another, and multigroup data need corrections for resonance overlap and
for spatial (heterogeneous) self-shielding in fuel pins [3, Ch. 10].

**Key points to remember.** (1) :math:`p` is computed exactly by Monte
Carlo or by a deterministic slowing-down recurrence in energy — both
agree. (2) NR and WR are approximations: WR suits wide, low-lying
resonances and low dilution; NR suits high dilution. (3) Self-shielding
is strongest at low dilution (little moderator per absorber). (4)
Doppler broadening conserves the resonance area but reduces shielding,
so :math:`p` decreases with temperature — a negative feedback. (5)
Multigroup codes import all this through Bondarenko self-shielding
tables.

.. _h-exercises-solutions-in-appendix-a-3:

4.8 (h) Exercises (solutions in Appendix A)
-------------------------------------------

**4.1** Show that without absorption, :math:`F(E) = S_{0}/E` satisfies
Eq. (4.1) for hydrogen, and that the flux per unit lethargy is constant.

**4.2** Prove that
:math:`\int_{- \infty}^{\infty}\psi(x,\xi)\, dx = \pi` for every
:math:`\xi` (area conservation) and derive
:math:`I_{\infty} \approx \pi\sigma_{0}\Gamma_{\gamma}/\left( 2E_{0} \right)`.
Evaluate it for our parameters and compare with 128.3 b computed over
4–50 eV.

**4.3** Compute the practical width
:math:`\Gamma_{p} = \Gamma\sqrt{\sigma_{0}/\sigma_{b}}` for
:math:`\sigma_{b} = 10` and 1000 b and compare with the energy loss
:math:`\left( 1 - \alpha_{U} \right)E_{0}` and
:math:`\left( 1 - \alpha_{H} \right)E_{0}`. Which approximation should
be used in each case?

**4.4** Explain why the Monte Carlo and deterministic results of Table
4.1 must agree, while NR and WR need not, and estimate how many
histories would be needed to resolve the 0.0002 difference between WR
and the deterministic result at :math:`\sigma_{d} = 10` b.

**4.5** Using Table 4.1, compute the Doppler coefficient
:math:`\frac{1}{p}\frac{dp}{dT}` between 300 and 1000 K at
:math:`\sigma_{d} = 100` b.

References for Chapter 4
------------------------

[3] Duderstadt & Hamilton (1976), Ch. 8 §I (Eqs. 8-4 to 8-13, 8-32,
8-33, 8-44), §II (Eqs. 8-68, 8-70, 8-72, 8-99 to 8-115, Fig. 8-3), Ch.
10. [9] NIST DLMF §7.19 (Voigt functions). [19] SCALE manual (resonance
self-shielding modules).

Chapter 5 — Recursive and Iterative Algorithms: Power, Wielandt, Krylov and Markov Chains
=========================================================================================

   **In simple words.** Most calculations are *repeated until nothing
   changes*: recompute the fission source until it settles, re-sweep the
   flux until it settles, take Metropolis steps until the averages
   settle. How fast “settling” happens is set by one number — the ratio
   of the second-largest to the largest eigenvalue. When that ratio is
   close to 1, plain iteration crawls; the art is to change the
   iteration so that the ratio becomes small (Wielandt shift, DSA,
   GMRES), or, in Monte Carlo, to choose steps so that successive
   samples forget each other quickly.

Both families reach their answers by iterating a map until it stops
changing: the power iteration of a :math:`k`-calculation (deterministic
and Monte Carlo), the source iteration of the within-group problem, and
the Markov chain of Metropolis sampling. This chapter treats each as a
recursion :math:`x^{(n + 1)} = \mathcal{M}\left( x^{(n)} \right)`,
derives its convergence rate from the eigenvalues of
:math:`\mathcal{M}`, and shows how to accelerate it.

.. _a-theory-and-illustration-3:

5.1 (a) Theory and illustration
-------------------------------

**Linear stationary iteration.** For :math:`x^{(n + 1)} = Mx^{(n)} + b`
the error obeys :math:`e^{(n + 1)} = Me^{(n)}`, so
:math:`\parallel e^{(n)} \parallel \sim \rho(M)^{n}`, with :math:`\rho`
the spectral radius. The number of iterations to reduce the error by a
factor :math:`\epsilon` is :math:`\ln\epsilon/\ln\rho` — for
:math:`\rho = 0.999` and :math:`\epsilon = 10^{- 8}`, about 18 400.

**Three accelerations, one idea.** Each replaces the slow
eigen-components of :math:`M` by something that removes them:

+--------------+--------------+-------------------------------------------+-------------------------------------------------------------------------------------------+
| **Method**   | **Family**   | **What it does**                          | **Effect on the convergence rate**                                                        |
+==============+==============+===========================================+===========================================================================================+
| Wielandt     | det. (also   | iterate                                   | DR                                                                                        |
| shift        | MC)          | :math:`\left( A - F/k_{e} \right)^{- 1}F` | :math:`= \frac{k_{1}}{k_{0}}\  \rightarrow \ \frac{1/k_{0} - 1/k_{e}}{1/k_{1} - 1/k_{e}}` |
|              |              | instead of :math:`A^{- 1}F`               |                                                                                           |
+--------------+--------------+-------------------------------------------+-------------------------------------------------------------------------------------------+
| DSA (Ch. 2)  | det.         | diffusion solve corrects the flat error   | :math:`\rho = c\  \rightarrow \ \rho \leq 0.2247c` [8]                                    |
|              |              | modes                                     |                                                                                           |
+--------------+--------------+-------------------------------------------+-------------------------------------------------------------------------------------------+
| Krylov       | det.         | finds the best combination of             | iterations :math:`\sim \sqrt{\kappa}`-like instead of :math:`1/(1 - \rho)`; no diffusion  |
| (GMRES)      |              | :math:`r,Kr,K^{2}r,\ldots`                | operator needed [21]                                                                      |
+--------------+--------------+-------------------------------------------+-------------------------------------------------------------------------------------------+
| Optimal      | MC           | balances acceptance against step length   | minimises the integrated autocorrelation time :math:`\tau_{int}`                          |
| Metropolis   |              |                                           |                                                                                           |
| step         |              |                                           |                                                                                           |
+--------------+--------------+-------------------------------------------+-------------------------------------------------------------------------------------------+

.. figure:: media/rId164.png
   :width: 4.08333in

   Iteration schemes as recursions, and the convergence test that must    accompany them.

**Markov chains as recursions.** The Metropolis walker of Chapter 1 is a
recursion
:math:`\mathbf{r}^{(n + 1)} = \mathcal{M}\left( \mathbf{r}^{(n)},\xi_{n} \right)`
whose transition kernel :math:`\mathcal{K}` has the target
:math:`|\psi|^{2}` as eigenfunction with eigenvalue 1. The second
eigenvalue :math:`\lambda_{2}` of :math:`\mathcal{K}` sets the
correlation between successive samples,
:math:`corr\left( E_{n},E_{n + t} \right) \sim \lambda_{2}^{t}`, and the
**integrated autocorrelation time** [24]

.. math:: \tau_{int} = \frac{1}{2} + \sum_{t = 1}^{\infty}\rho(t),\quad\quad\sigma^{2}\left( \bar{E} \right) = \frac{2\tau_{int}}{N}Var(E),\quad\quad N_{eff} = \frac{N}{2\tau_{int}},\quad\quad(5.1)

measures how many steps make one independent sample. It is the Monte
Carlo counterpart of :math:`1/(1 - \rho)` for a deterministic iteration,
and it explains the blocking plateau of Chapter 1.

.. _b-analytical-schemes-2:

5.2 (b) Analytical schemes
--------------------------

**Wielandt shift.** Starting from :math:`A\phi = \frac{1}{k}F\phi` and
subtracting :math:`\frac{1}{k_{e}}F\phi` from both sides,

.. math:: \left( A - \frac{1}{k_{e}}F \right)\phi = \left( \frac{1}{k} - \frac{1}{k_{e}} \right)F\phi.\quad\quad(5.2)

Power iteration on (5.2) converges to the eigenvalue
:math:`\mu = 1/k - 1/k_{e}` of smallest modulus of the shifted problem;
its dominance ratio is

.. math:: {DR}_{W} = \frac{1/k_{0} - 1/k_{e}}{1/k_{1} - 1/k_{e}} \ll \frac{k_{1}}{k_{0}}\quad\text{when }k_{e} \gtrsim k_{0}.\quad\quad(5.3)

The price is a shifted operator that becomes nearly singular as
:math:`k_{e} \rightarrow k_{0}` (and indefinite if
:math:`k_{e} < k_{0}`): the inner solves get harder. Our code updates
:math:`k_{e} = k^{(n)} + \delta` with :math:`\delta = 0.05`, so
:math:`{DR}_{W}` shrinks as :math:`k^{(n)}` converges. In Monte Carlo,
Wielandt’s method generates part of the next generation within the
current one and reduces the generation-to-generation correlation of
Chapter 1 at the cost of longer histories.

**GMRES.** For :math:`(I - K)\phi = b` (:math:`K` = one transport sweep
of the scattering source), GMRES(:math:`m`) builds an orthonormal basis
:math:`V_{m}` of the Krylov space
:math:`\mathcal{K}_{m} = span\{ r_{0},(I - K)r_{0},\ldots\}` by
Arnoldi’s process, :math:`\,(I - K)V_{m} = V_{m + 1}{\bar{H}}_{m}`, and
chooses :math:`\phi_{m} = \phi_{0} + V_{m}y` minimising
:math:`\parallel b - (I - K)\phi_{m} \parallel_{2} = \parallel \beta e_{1} - {\bar{H}}_{m}y \parallel_{2}`,
solved with Givens rotations [21]. Each iteration costs one sweep —
exactly like source iteration — but the residual is minimised over the
whole Krylov space rather than following the dominant eigenvector.

.. _c-numerical-schemes-4:

5.3 (c) Numerical schemes
-------------------------

- **Wielandt:** one-group diffusion (Chapter 2 discretisation), Ua
  material, half-slab of thickness :math:`a`, 400 cells; tridiagonal
  solve of :math:`\left( A - F/k_{e} \right)` each outer; stop at
  :math:`|\Delta k| < 10^{- 10}`.
- **GMRES(**\ :math:`m`\ **=20):** restarted, modified Gram–Schmidt,
  Givens rotations, stop at
  :math:`\parallel r \parallel < 10^{- 8} \parallel b \parallel`; the
  same :math:`S_{8}` diamond-difference sweep as Chapter 2 (100 mfp
  slab, 1000 cells); compared with source iteration (stop when
  successive iterates differ by :math:`< 10^{- 8}` relative) and with
  DSA.
- **Autocorrelation:** Metropolis chain for hydrogen
  (:math:`\alpha = 0.9`), :math:`2 \times 10^{5}` steps after 10 000
  equilibration steps; :math:`\tau_{int}` by Sokal’s automatic window
  (stop the sum at :math:`t \geq 6\tau_{int}`) [24].

.. _d-codes-python-3-and-fortran-90-4:

5.4 (d) Codes — Python 3 and Fortran 90
---------------------------------------

``iter_demo.py`` and ``iter_demo.f90`` (Appendix C), modes ``wielandt``,
``gmres``, ``autocorr``. The Fortran GMRES core:

::

   do j = 1, m
      call applyA(V(:,j), wv) ; sweeps = sweeps + 1          ! one transport sweep
      do i = 1, j                                            ! modified Gram-Schmidt
         H(i,j) = sum(wv*V(:,i)) ; wv = wv - H(i,j)*V(:,i)
      end do
      H(j+1,j) = sqrt(sum(wv*wv)) ; V(:,j+1) = wv/H(j+1,j)
      do i = 1, j - 1                                        ! previous Givens rotations
         tq = cs(i)*H(i,j) + sn(i)*H(i+1,j)
         H(i+1,j) = -sn(i)*H(i,j) + cs(i)*H(i+1,j) ; H(i,j) = tq
      end do
      den = hypot(H(j,j), H(j+1,j)) ; cs(j) = H(j,j)/den ; sn(j) = H(j+1,j)/den
      H(j,j) = den ; H(j+1,j) = 0.0_dp
      gv(j+1) = -sn(j)*gv(j) ; gv(j) = cs(j)*gv(j)           ! |gv(j+1)| = residual norm
      if (abs(gv(j+1)) < 1.0e-8_dp*bnorm) exit
   end do

**Cross-check.** Python and Fortran give identical iteration counts and
printed values (e.g. Wielandt 86/10 iterations at :math:`a = 30` cm,
:math:`k = 2.1816218179`; GMRES 414 sweeps,
:math:`\phi_{mid} = 875.926700`; :math:`\tau_{int} = 10.24` at
:math:`\delta = 1`).

.. _e-verification-4:

5.5 (e) Verification
--------------------

**Same eigenvalue, fewer iterations.** Wielandt and power iteration
converge to the same :math:`k` (to :math:`4 \times 10^{- 10}`):

+--------------------+---------------------+--------------+--------------+--------------+
| **half-thickness** | **dominance ratio** | **power      | **Wielandt   | :math:`k`    |
| :math:`a` **(cm)** | :math:`k_{1}/k_{0}` | iterations** | iterations** |              |
+====================+=====================+==============+==============+==============+
| 10                 | 0.393               | 24           | 8            | 1.8389304039 |
+--------------------+---------------------+--------------+--------------+--------------+
| 30                 | 0.804               | 86           | 10           | 2.1816218179 |
+--------------------+---------------------+--------------+--------------+--------------+
| 100                | 0.976               | 585          | 28           | 2.2430706374 |
+--------------------+---------------------+--------------+--------------+--------------+

*Table 5.1 — Wielandt shift (*\ :math:`k_{e} = k^{(n)} + 0.05`\ *)
against power iteration.* The power-iteration count grows like
:math:`1/(1 - DR)`; the Wielandt count hardly changes.

.. figure:: media/rId171.png
   :width: 3.61667in

   Convergence history for :math:`a = 100` cm: power iteration against    Wielandt shift.

**Within-group solvers** (:math:`S_{8}`, 100 mfp, 1000 cells, uniform
source):

+-----------+----------+--------------------+-------------+--------------------+--------------+
| :math:`c` | **SI     | :math:`\phi_{mid}` | **GMRES(20) | :math:`\phi_{mid}` | **DSA        |
|           | sweeps** | **(SI)**           | sweeps**    | **(GMRES)**        | iterations** |
+===========+==========+====================+=============+====================+==============+
| 0.9       | 154      | 9.999999           | 30          | 10.000000          | 10           |
+-----------+----------+--------------------+-------------+--------------------+--------------+
| 0.99      | 1356     | 99.968146          | 100         | 99.968241          | 10           |
+-----------+----------+--------------------+-------------+--------------------+--------------+
| 0.999     | 9005     | 875.920088         | 414         | 875.926700         | 10           |
+-----------+----------+--------------------+-------------+--------------------+--------------+

*Table 5.2 — Source iteration, GMRES and DSA.* At the slab centre the
infinite-medium value :math:`\phi = 1/(1 - c)` is reached for
:math:`c = 0.9` (10.0). GMRES needs 5–22 times fewer sweeps than SI;
DSA, which adds a diffusion solve per sweep, is the fastest — and the
two accelerations can be combined (DSA-preconditioned GMRES).

5.6 (f) Error, eigen-structure and convergence
----------------------------------------------

**Iteration error from the spectral radius.** At :math:`c = 0.999`, SI
stopped when successive iterates differed by :math:`10^{- 8}` relative,
but its answer differs from GMRES by :math:`6.6 \times 10^{- 3}` —
exactly the predicted
:math:`\delta\rho/(1 - \rho) = 10^{- 8} \times 875.9 \times 0.999/0.001 \approx 8.8 \times 10^{- 3}`.
The GMRES residual criterion bounds the true error because it measures
:math:`b - (I - K)\phi`, not the step size.

**Autocorrelation time against step size.** For the VMC chain the
integrated autocorrelation time is minimal,
:math:`\tau_{int} \approx 6`, at :math:`\delta \approx 2` bohr with
acceptance 0.61; too small steps (:math:`\delta = 0.1`: acceptance 0.98)
give :math:`\tau_{int} = 443`, too large (:math:`\delta = 8`: acceptance
0.12) give 67. The commonly quoted target “acceptance ≈ 0.5” is near the
optimum here.

+--------------------+---------+---------+---------+-------+-------+-------+-------+-------+-------+
| :math:`\delta`     | **0.1** | **0.2** | **0.5** | **1** | **2** | **3** | **4** | **6** | **8** |
| **(bohr)**         |         |         |         |       |       |       |       |       |       |
+====================+=========+=========+=========+=======+=======+=======+=======+=======+=======+
| acceptance         | 0.98    | 0.96    | 0.89    | 0.79  | 0.61  | 0.46  | 0.35  | 0.20  | 0.12  |
+--------------------+---------+---------+---------+-------+-------+-------+-------+-------+-------+
| :math:`\tau_{int}` | 443     | 182     | 26.8    | 10.6  | 6.1   | 7.3   | 10.8  | 33.8  | 67.2  |
+--------------------+---------+---------+---------+-------+-------+-------+-------+-------+-------+

.. figure:: media/rId175.png
   :width: 3.61667in

   Integrated autocorrelation time of the Metropolis chain against step    size (labels: acceptance ratio).

At :math:`\delta = 1`, :math:`N = 10^{5}`: naive error
:math:`2.9 \times 10^{- 4}`, :math:`\tau_{int} = 10.2`,
:math:`N_{eff} = 4882`, corrected error :math:`1.30 \times 10^{- 3}` —
consistent with the blocking plateau of Chapter 1.

.. _g-known-faults-and-pitfalls-with-demonstrations-4:

5.7 (g) Known faults and pitfalls — with demonstrations
-------------------------------------------------------

**Pitfall 1 — stopping on the step size.** Shown in Table 5.2: a slow
iteration’s step is tiny long before its error is. Always estimate
:math:`\rho` and use :math:`\delta\rho/(1 - \rho)`, or a residual.

**Pitfall 2 — a Wielandt shift below the eigenvalue.** If
:math:`k_{e} < k_{0}`, :math:`A - F/k_{e}` is indefinite and the
iteration converges to the wrong mode or diverges. Keep :math:`k_{e}`
above the current estimate and do not let :math:`\delta` shrink too
fast.

**Pitfall 3 — GMRES restarts.** Restarting too often (:math:`m` small)
can stall GMRES on problems with clustered eigenvalues near 1; increase
:math:`m` or precondition (DSA).

**Pitfall 4 — “efficient-looking” Metropolis.** A high acceptance ratio
feels safe but means tiny steps and huge :math:`\tau_{int}` (443 at 98%
acceptance). Report :math:`\tau_{int}` or a blocking analysis, never
just the acceptance.

**Key points to remember.** (1) An iteration converges like
:math:`\rho^{n}`; the number of iterations grows like
:math:`1/(1 - \rho)`. (2) Wielandt shifting cut 585 outer iterations to
28; GMRES cut 9005 sweeps to 414; DSA needs about 10 whatever :math:`c`.
(3) Never stop on a small *step* alone: estimate the remaining error as
:math:`\delta\rho/(1 - \rho)` or use the residual. (4) For Markov chains
report the integrated autocorrelation time :math:`\tau_{int}`; a high
acceptance ratio is not a sign of efficiency.

.. _h-exercises-solutions-in-appendix-a-4:

5.8 (h) Exercises (solutions in Appendix A)
-------------------------------------------

**5.1** Using Eq. (5.3), compute :math:`{DR}_{W}` for :math:`a = 100` cm
with :math:`k_{0} = 2.24307`, :math:`k_{1} = 0.976\, k_{0}` and
:math:`k_{e} = k_{0} + 0.05`. How many iterations should a factor
:math:`10^{- 10}` take? Compare with Table 5.1.

**5.2** Show that one GMRES iteration minimises the residual over
:math:`span\{ r_{0}\}` and that GMRES never needs more iterations than
the number of distinct eigenvalues of :math:`I - K` (in exact
arithmetic).

**5.3** For an AR(1) process
:math:`X_{n + 1} = \lambda X_{n} + \epsilon_{n}`, show that
:math:`\tau_{int} = \frac{1}{2}\frac{1 + \lambda}{1 - \lambda}`, and
relate this to the blocking plateau.

**5.4** Explain why DSA needs only 10 iterations for every :math:`c` in
Table 5.2, using Eq. (2.10).

References for Chapter 5
------------------------

[1] Lewis & Miller (1984), Secs. 2-4, 3-5. [2] Kalos & Whitlock (2008),
Sec. 3.7. [8] Adams & Larsen (2002). [21] Saad & Schultz (1986). [24]
Sokal (1997).

Chapter 6 — Convergence Theory for Both Families
================================================

   **In simple words.** “Converged” means three different things. A
   *discretised* answer converges when making the mesh finer stops
   changing it — but only if the scheme is **stable**. An *iteration*
   converges when the remaining error is small — not merely the last
   step. A *Monte Carlo* answer converges when the error bar is honest —
   which we can test by repeating the calculation many times and
   checking that the true value falls inside the bar about 68% of the
   time.

Chapters 1–5 measured convergence orders case by case. This chapter
states the theory behind them in one place — what “converges” means for
a discretisation, an iteration and a statistical estimate — and tests
the two assumptions that are most often violated in practice:
*stability* of a discretisation and *validity of the error bar* of a
Monte Carlo tally.

.. _a-theory-and-illustration-4:

6.1 (a) Theory and illustration
-------------------------------

**Three kinds of convergence.**

+----------------+-------------------------------------+---------------------+-------------------------------+-------------+
| **Kind**       | **Quantity**                        | **Converges if**    | **Rate**                      | **Test**    |
+================+=====================================+=====================+===============================+=============+
| Discretisation | :math:`u_{h} \rightarrow u` as      | consistent **and**  | :math:`O\left( h^{p} \right)` | observed    |
|                | :math:`h \rightarrow 0`             | stable (Lax) [23]   |                               | order,      |
|                |                                     |                     |                               | Richardson, |
|                |                                     |                     |                               | GCI [22]    |
+----------------+-------------------------------------+---------------------+-------------------------------+-------------+
| Iteration      | :math:`x^{(n)} \rightarrow x_{h}`   | :math:`\rho(M) < 1` | :math:`\rho^{n}`              | spectral    |
|                |                                     |                     |                               | radius,     |
|                |                                     |                     |                               | residual    |
|                |                                     |                     |                               | (Ch. 5)     |
+----------------+-------------------------------------+---------------------+-------------------------------+-------------+
| Statistical    | :math:`{\bar{G}}_{N} \rightarrow G` | finite variance     | :math:`N^{- 1/2}`             | coverage,   |
|                |                                     | (CLT)               |                               | VOV, FOM    |
|                |                                     |                     |                               | stability   |
+----------------+-------------------------------------+---------------------+-------------------------------+-------------+

A complete calculation has all three: a Monte Carlo :math:`k`-eigenvalue
run has statistical error, an iteration (source convergence) and — with
multigroup data — a discretisation in energy; an :math:`S_{N}` result
has discretisation and iteration error. Each must be shown to be small.

**Lax equivalence theorem** [23]. For a well-posed linear problem and a
consistent discretisation, stability is necessary and sufficient for
convergence. *Consistency* (the scheme reproduces the equation as
:math:`h \rightarrow 0`) is easy to check by Taylor expansion;
*stability* (errors are not amplified without bound) is the condition
that fails in practice.

**Central limit theorem and its fine print.** :math:`{\bar{G}}_{N}` is
asymptotically normal with :math:`\sigma/\sqrt{N}` *if* the score has a
finite variance and *if* :math:`N` is large enough that the sample has
explored the tail of the score distribution. The Berry–Esseen bound
makes “large enough” quantitative: the error of the normal approximation
is at most :math:`C\, E|g - G|^{3}/\left( \sigma^{3}\sqrt{N} \right)` —
large for skewed, rare-event scores. Two diagnostics follow (both used
by MCNP):

.. math:: R = \frac{s_{\bar{G}}}{\bar{G}},\quad\quad VOV = \frac{\sum\left( g_{i} - \bar{g} \right)^{4}}{\lbrack\sum\left( g_{i} - \bar{g} \right)^{2}\rbrack^{2}} - \frac{1}{N},\quad\quad(6.1)

the relative error and the relative variance of the variance; an error
bar is trustworthy only if :math:`R \lesssim 0.05`–:math:`0.1`,
:math:`VOV < 0.1`, and both fall as :math:`1/N`.

.. _b-analytical-schemes-3:

6.2 (b) Analytical schemes
--------------------------

**Consistency and stability of three streaming schemes.** For
:math:`\mu\psi' + \psi = 0` on cells of optical width :math:`\tau`,
writing :math:`r = \tau/\mu`,

.. math:: \text{explicit Euler: }\psi_{i + 1} = (1 - r)\psi_{i},\quad\quad\text{implicit (step): }\psi_{i + 1} = \frac{\psi_{i}}{1 + r},\quad\quad\text{diamond: }\psi_{i + 1} = \frac{1 - r/2}{1 + r/2}\psi_{i}.\quad\quad(6.2)

All three are consistent with :math:`e^{- r}` (truncation errors
:math:`O\left( r^{2} \right)`, :math:`O\left( r^{2} \right)`,
:math:`O\left( r^{3} \right)` per cell, i.e. orders 1, 1, 2). Stability
requires the amplification factor to have modulus :math:`\leq 1`:
implicit and diamond satisfy this for every :math:`r` (A-stable);
explicit Euler only for :math:`r \leq 2`. By Lax, explicit Euler
converges only once the mesh is fine enough — and gives nonsense before
that.

**Richardson extrapolation and the grid convergence index.** With
results :math:`u_{1},u_{2},u_{3}` on meshes refined by a factor 2, the
observed order is
:math:`p = \log_{2}\frac{u_{3} - u_{2}}{u_{2} - u_{1}}`, the
extrapolated value
:math:`u_{\infty} \approx u_{1} + \frac{u_{1} - u_{2}}{2^{p} - 1}`, and
Roache’s grid convergence index [22]

.. math:: GCI = F_{s}\frac{\left| \left( u_{1} - u_{2} \right)/u_{1} \right|}{2^{p} - 1},\quad\quad F_{s} = 1.25\ \text{(three meshes)},\quad\quad(6.3)

is a conservative relative error band for :math:`u_{1}`.

**Coverage.** If the CLT holds, the interval :math:`\bar{G} \pm \sigma`
contains :math:`G` with probability 0.683 and
:math:`\bar{G} \pm 2\sigma` with 0.954. Measuring these frequencies over
many independent replicas is the most direct test of a Monte Carlo error
bar.

.. _c-numerical-schemes-5:

6.3 (c) Numerical schemes
-------------------------

- **Stability study:** exit flux of a pure absorber, :math:`T = 4`,
  :math:`\mu = 0.5` (exact :math:`e^{- 8} = 3.354626 \times 10^{- 4}`),
  1 to 256 cells, three schemes (6.2).
- **Coverage study:** :math:`R` replicas of the beam-transmission
  problem, each with its own random-number stream obtained by skip-ahead
  (:math:`10^{9}` numbers per replica, Chapter 3); reference values
  exact (:math:`e^{- T}`) or from :math:`S_{256}` with 4000–8000 cells
  (0.356501 for :math:`T = 2`, :math:`c = 0.9`; 0.076650 for
  :math:`T = 5`, :math:`c = 0.9`).
- **GCI:** the three finest :math:`S_{16}` meshes of Chapter 2.

Codes: ``conv_demo.py`` / ``conv_demo.f90`` (Appendix C), modes
``coverage`` and ``stability``; identical output in both languages.

6.4 (d)–(e) Results and verification
------------------------------------

**Lax equivalence demonstrated** (exit flux, exact
:math:`3.3546 \times 10^{- 4}`):

+-----------+--------------+------------------------------+------------------------------+-------------------------------+
| **cells** | :math:`\tau` | **explicit Euler**           | **implicit (step)**          | **diamond difference**        |
+===========+==============+==============================+==============================+===============================+
| 1         | 4.0          | −7.0                         | 0.111                        | −0.600                        |
+-----------+--------------+------------------------------+------------------------------+-------------------------------+
| 2         | 2.0          | +9.0                         | 0.0400                       | 0.111                         |
+-----------+--------------+------------------------------+------------------------------+-------------------------------+
| 4         | 1.0          | 1.0                          | 0.0123                       | 0.0                           |
+-----------+--------------+------------------------------+------------------------------+-------------------------------+
| 8         | 0.5          | 0.0                          | :math:`3.91 \times 10^{- 3}` | :math:`1.52 \times 10^{- 4}`  |
+-----------+--------------+------------------------------+------------------------------+-------------------------------+
| 32        | 0.125        | :math:`1.00 \times 10^{- 4}` | :math:`7.92 \times 10^{- 4}` | :math:`3.22 \times 10^{- 4}`  |
+-----------+--------------+------------------------------+------------------------------+-------------------------------+
| 256       | 0.0156       | :math:`2.95 \times 10^{- 4}` | :math:`3.79 \times 10^{- 4}` | :math:`3.352 \times 10^{- 4}` |
+-----------+--------------+------------------------------+------------------------------+-------------------------------+

*Table 6.1 — Consistent schemes, different stability.* Explicit Euler
gives −7, +9 and 1 for coarse cells (:math:`r > 2`, unstable) and
converges only once :math:`r < 2`; the implicit scheme is stable but
first order (still 13% high at 256 cells); diamond difference is stable
and second order but *oscillates* (negative at one cell, zero at four) —
the negative-flux pitfall of Chapter 2.

.. figure:: media/rId186.png
   :width: 3.73333in

   Lax equivalence: consistency plus stability gives convergence; the    shaded region is where explicit Euler is unstable.

**Do Monte Carlo error bars mean what they say?** (1000 replicas each;
Fortran and Python identical):

+------------------+-----------+-----------------------------------------+-----------------------------------------+-----------+----------+--------------+
| **problem**      | :math:`N` | :math:`P\left( |err| < 1\sigma \right)` | :math:`P\left( |err| < 2\sigma \right)` | **mean**  | **mean   | **zero-score |
|                  | **per     |                                         |                                         | :math:`R` | VOV**    | replicas**   |
|                  | replica** |                                         |                                         |           |          |              |
+==================+===========+=========================================+=========================================+===========+==========+==============+
| :math:`T = 2`,   | 1000      | 0.690                                   | 0.962                                   | 0.080     | 0.005    | 0            |
| :math:`c = 0`,   |           |                                         |                                         |           |          |              |
| analog           |           |                                         |                                         |           |          |              |
+------------------+-----------+-----------------------------------------+-----------------------------------------+-----------+----------+--------------+
| :math:`T = 2`,   | 1000      | 0.680                                   | 0.943                                   | 0.043     | 0.0004   | 0            |
| :math:`c = 0.9`, |           |                                         |                                         |           |          |              |
| analog           |           |                                         |                                         |           |          |              |
+------------------+-----------+-----------------------------------------+-----------------------------------------+-----------+----------+--------------+
| :math:`T = 5`,   | 1000      | 0.660                                   | 0.954                                   | 0.111     | 0.010    | 0            |
| :math:`c = 0.9`, |           |                                         |                                         |           |          |              |
| analog           |           |                                         |                                         |           |          |              |
+------------------+-----------+-----------------------------------------+-----------------------------------------+-----------+----------+--------------+
| :math:`T = 5`,   | 1000      | 0.682                                   | 0.950                                   | 0.077     | 0.010    | 0            |
| :math:`c = 0.9`, |           |                                         |                                         |           |          |              |
| implicit capture |           |                                         |                                         |           |          |              |
+------------------+-----------+-----------------------------------------+-----------------------------------------+-----------+----------+--------------+
| :math:`T = 10`,  | 2000      | **0.096**                               | **0.100**                               | 0.99      | **0.98** | **0.90**     |
| :math:`c = 0`,   |           |                                         |                                         |           |          |              |
| analog           |           |                                         |                                         |           |          |              |
+------------------+-----------+-----------------------------------------+-----------------------------------------+-----------+----------+--------------+
| *theory          |           | *0.683*                                 | *0.954*                                 |           |          |              |
| (normal)*        |           |                                         |                                         |           |          |              |
+------------------+-----------+-----------------------------------------+-----------------------------------------+-----------+----------+--------------+

*Table 6.2 — Coverage of Monte Carlo confidence intervals.* For
well-sampled tallies the quoted intervals have exactly the advertised
coverage. In the deep-penetration case 90% of the replicas score nothing
and report :math:`0 \pm 0`; the interval covers the truth in only 10% of
replicas, and the diagnostics flag it: :math:`R \approx 1` and VOV
:math:`\approx 1`, far above the 0.1 limits.

**Grid convergence index of the** :math:`S_{N}` **eigenvalue.** From the
three finest meshes of Chapter 2 (Ua-1-0-SL, :math:`S_{16}`-DG):
:math:`p = 1.97`, :math:`GCI = 1.8 \times 10^{- 7}` on
:math:`k = 1.00000061`; the true discretisation error relative to the
Richardson value is :math:`1.4 \times 10^{- 7}` — inside the GCI band.

6.5 (f) Summary of observed orders in these notes
-------------------------------------------------

+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| **Method**      | **Quantity**            | **Theory**                        | **Observed**                                   | **Chapter** |
+=================+=========================+===================================+================================================+=============+
| Monte Carlo     | RMS error vs :math:`N`  | −1/2                              | −0.493                                         | 1           |
| (any estimator) |                         |                                   |                                                |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Diamond         | :math:`k` vs :math:`h`  | 2                                 | 1.995–2.002                                    | 2           |
| difference      |                         |                                   |                                                |             |
| (:math:`S_{N}`) |                         |                                   |                                                |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Gauss–Legendre  | :math:`k` vs :math:`N`  | algebraic                         | −2.10                                          | 2           |
| :math:`S_{N}`,  |                         |                                   |                                                |             |
| vacuum slab     |                         |                                   |                                                |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Double-Gauss    | :math:`k` vs :math:`N`  | spectral-like                     | :math:`10^{- 2} \rightarrow 5 \times 10^{- 7}` | 2           |
| :math:`S_{N}`   |                         |                                   | from :math:`S_{4}` to :math:`S_{8}`            |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Finite-volume   | :math:`k` vs :math:`h`  | 2                                 | 2.000                                          | 2           |
| diffusion       |                         |                                   |                                                |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Collision       | :math:`k` vs :math:`h`  | 2                                 | ≈ 2                                            | 2           |
| probability     |                         |                                   |                                                |             |
| (flat source)   |                         |                                   |                                                |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Finite          | :math:`E_{n}` vs        | 2                                 | 1.999                                          | 2           |
| differences,    | :math:`h`               |                                   |                                                |             |
| hydrogen        |                         |                                   |                                                |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Numerov,        | :math:`E_{1}` vs        | 4                                 | 3.997                                          | App. B      |
| hydrogen        | :math:`h`               |                                   |                                                |             |
| (series start)  |                         |                                   |                                                |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Numerov, naive  | :math:`E_{1}` vs        | (4)                               | 1.97                                           | App. B      |
| start           | :math:`h`               |                                   |                                                |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Source          | error per sweep         | :math:`\rho = c`                  | :math:`\rho = c` to 4 digits                   | 2           |
| iteration       |                         |                                   |                                                |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| DSA             | error per sweep         | :math:`\rho \leq 0.2247c`         | 0.079–0.197                                    | 2           |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Power iteration | error per outer         | DR                                | :math:`\propto 1/(1 - DR)` iterations          | 5           |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Neumann series  | :math:`T_{n + 1}/T_{n}` | :math:`\rho\left( cP^{T} \right)` | 0.704717 = 0.704717                            | 3           |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+
| Deterministic   | :math:`p` vs            | 2                                 | converged to :math:`10^{- 6}`                  | 4           |
| slowing down    | :math:`\Delta u`        |                                   |                                                |             |
+-----------------+-------------------------+-----------------------------------+------------------------------------------------+-------------+

*Table 6.3 — Every convergence claim in the notes, theory against
measurement.*

.. _g-known-faults-and-pitfalls-with-demonstrations-5:

6.6 (g) Known faults and pitfalls — with demonstrations
-------------------------------------------------------

**Pitfall 1 — convergence to the wrong answer.** Finite-volume diffusion
converges with perfect order 2 to :math:`k = 0.9072` for a slab whose
true :math:`k` is 1 (Chapter 2). Convergence verifies the *solution of
the equations*, never the *equations themselves* (validation).

**Pitfall 2 — “converged” because unstable schemes have not yet been
refined.** Table 6.1, explicit Euler: two coarse meshes give −7 and +9;
a student who compares them concludes nothing converges, but one who
compares 4 and 8 cells sees 1.0 and 0.0 and may believe the answer is 0.

**Pitfall 3 — a zero result with zero error.** Table 6.2, last row: most
replicas report :math:`0 \pm 0`. A tally with no scores is not a
measurement of zero; it is the absence of a measurement.

**Pitfall 4 — false iterative convergence.** Chapter 5: a step of
:math:`10^{- 8}` hid an error of :math:`7 \times 10^{- 3}`.

**Pitfall 5 — correlated samples.** Chapter 1: local tallies in a
high-DR system have error bars 7.8 times too small; coverage would be
far below 68%.

**Key points to remember.** (1) Lax: consistency + stability =
convergence; an unstable scheme can give −7 and +9 for an answer of
0.0003. (2) Measure the observed order and use Richardson/GCI to
estimate discretisation error. (3) Monte Carlo error bars are honest for
well-sampled tallies (68%/95% coverage) and dishonest for rare events
(10% coverage) — check :math:`R`, VOV and the number of non-zero scores.
(4) Converging is not validating: a converged diffusion answer can be 9%
wrong.

.. _h-exercises-solutions-in-appendix-a-5:

6.7 (h) Exercises (solutions in Appendix A)
-------------------------------------------

**6.1** Show that the truncation error of diamond difference per cell is
:math:`r^{3}/12` and that of the step scheme :math:`r^{2}/2`, and hence
derive the global orders 2 and 1.

**6.2** For a Bernoulli score with :math:`p \ll 1`, show that
:math:`R \approx 1/\sqrt{Np}` and :math:`VOV \approx 1/(Np)`. For
:math:`p = e^{- 10}` and :math:`N = 2000`, compute both and compare with
Table 6.2.

**6.3** Compute the GCI for the diffusion eigenvalue from the meshes 80,
160, 320 cells of Chapter 2 and check whether the exact diffusion
eigenvalue lies inside the band.

**6.4** Explain why coverage of 1σ intervals is 0.66–0.69 rather than
exactly 0.683 in Table 6.2 (sampling error of a frequency over 1000
replicas).

References for Chapter 6
------------------------

[2] Kalos & Whitlock (2008), Secs. 2.6–2.8. [4] Lux & Koblinger (1991),
Ch. 7. [22] Roache (1994). [23] Lax & Richtmyer (1956). [18] MCNP6.2
manual (tally statistical checks).

Chapter 7 — Production Codes: Two Classic Problems in OpenMC, MCNP, Geant4 and SCALE
====================================================================================

7.0 Getting to know the four codes — an introduction for beginners
------------------------------------------------------------------

**In simple words.** All four programs do what our small Monte Carlo
codes of Chapter 1 do: follow neutrons one by one, from birth to death,
and count what we ask them to count. What changes is the scale: real 3-D
geometry, real materials, continuous-energy nuclear data for hundreds of
nuclides, and tested statistics. Each program has a different way of
*describing* the problem to it:

+----------------------+---------------------+-------------------+-----------------+------------------------+
|                      | **Geant4**          | **MCNP6**         | **OpenMC**      | **SCALE**              |
+======================+=====================+===================+=================+========================+
| What it is           | C++ **toolkit**:    | ready program,    | ready program,  | **package** of         |
|                      | you write a program | text **input      | **Python**      | sequences (MC and      |
|                      |                     | deck**            | builds the      | deterministic)         |
|                      |                     |                   | input           |                        |
+----------------------+---------------------+-------------------+-----------------+------------------------+
| Main use             | detectors, medical, | criticality,      | reactor         | criticality safety,    |
|                      | space, high-energy  | shielding,        | physics,        | shielding, reactor     |
|                      | physics             | detectors         | criticality,    | physics, licensing     |
|                      |                     |                   | depletion       |                        |
+----------------------+---------------------+-------------------+-----------------+------------------------+
| Licence              | free, open source   | export-controlled | free, open      | export-controlled      |
|                      |                     | (RSICC)           | source          | (RSICC / ORNL)         |
+----------------------+---------------------+-------------------+-----------------+------------------------+
| Nuclear data         | G4NDL (from         | ACE tables        | HDF5 libraries  | AMPX libraries (CE and |
|                      | evaluated files)    | (``.80c`` …)      |                 | multigroup)            |
+----------------------+---------------------+-------------------+-----------------+------------------------+
| :math:`k`-eigenvalue | no (fixed source    | yes (``KCODE``)   | yes             | yes (CSAS / KENO,      |
|                      | only)               |                   | (``eigenvalue`` | Shift)                 |
|                      |                     |                   | mode)           |                        |
+----------------------+---------------------+-------------------+-----------------+------------------------+
| You run it with      | ``./myapp run.mac`` | ``mcnp6 i=input`` | ``openmc`` or   | ``scalerte input.inp`` |
|                      |                     |                   | ``model.run()`` | or Fulcrum             |
+----------------------+---------------------+-------------------+-----------------+------------------------+

7.0.1 Geant4
~~~~~~~~~~~~

**What it is.** Geant4 is a C++ library, not a ready-made program [15],
[25]. You write a small application: you describe the geometry and
materials, choose a physics list, define the source, and decide what to
score. The toolkit does all the transport. Geant4 does not provide
default behaviour for the mandatory user classes; the run manager checks
that they exist when the run is initialised and started [25].

**How to install and build.** Install Geant4 (version 11 or later) with
its data sets, including the neutron data G4NDL (CMake option
``GEANT4_INSTALL_DATA=ON``), then build your application with CMake:

::

   mkdir build && cd build
   cmake ..            # finds Geant4 through Geant4Config.cmake
   make -j4
   ./nsrc runA.mac     # run with a macro file

**The main classes (what you write).**

+--------------------------------------------------------+----------------+-------------------+--------------------------+
| **Class**                                              | **Mandatory?** | **What it does**  | **In our application     |
|                                                        |                |                   | (Section 7.4)**          |
+========================================================+================+===================+==========================+
| ``main()``                                             | yes            | creates           | ``nsrc.cc``              |
|                                                        |                | ``G4RunManager``, |                          |
|                                                        |                | registers the     |                          |
|                                                        |                | classes below,    |                          |
|                                                        |                | executes the      |                          |
|                                                        |                | macro             |                          |
+--------------------------------------------------------+----------------+-------------------+--------------------------+
| ``G4VUserDetectorConstruction::Construct()``           | yes            | materials, solids | PE block, Pb slab, 15    |
|                                                        |                | (``G4Box``,       | He-3 spheres; Godiva     |
|                                                        |                | ``G4Orb``\ …),    |                          |
|                                                        |                | logical and       |                          |
|                                                        |                | physical volumes  |                          |
+--------------------------------------------------------+----------------+-------------------+--------------------------+
| Physics list (e.g. ``QGSP_BIC_HP``)                    | yes            | which particles   | ``QGSP_BIC_HP`` +        |
|                                                        |                | and interactions; | ``G4ThermalNeutrons``    |
|                                                        |                | ``_HP`` =         |                          |
|                                                        |                | high-precision    |                          |
|                                                        |                | neutron data      |                          |
|                                                        |                | below 20 MeV      |                          |
+--------------------------------------------------------+----------------+-------------------+--------------------------+
| ``G4VUserActionInitialization::Build()``               | yes            | creates the user  | ``ActionInitialization`` |
|                                                        |                | actions           |                          |
+--------------------------------------------------------+----------------+-------------------+--------------------------+
| ``G4VUserPrimaryGeneratorAction::GeneratePrimaries()`` | yes            | the source: one   | isotropic Watt neutron   |
|                                                        |                | primary particle  |                          |
|                                                        |                | per event         |                          |
+--------------------------------------------------------+----------------+-------------------+--------------------------+
| ``G4UserRunAction``                                    | optional       | begin/end of run: | writes                   |
|                                                        |                | open files,       | ``nsrc_problemA.csv``    |
|                                                        |                | normalise, write  |                          |
|                                                        |                | results           |                          |
+--------------------------------------------------------+----------------+-------------------+--------------------------+
| ``G4UserEventAction``, ``G4UserTrackingAction``        | optional       | begin/end of each | —                        |
|                                                        |                | event or track    |                          |
+--------------------------------------------------------+----------------+-------------------+--------------------------+
| ``G4UserSteppingAction::UserSteppingAction()``         | optional       | called after      | track length in          |
|                                                        |                | **every step**:   | detectors, He-3          |
|                                                        |                | the place for     | reactions                |
|                                                        |                | custom scoring    |                          |
+--------------------------------------------------------+----------------+-------------------+--------------------------+

**How Geant4 processes a calculation.** The vocabulary is *run → event →
track → step* [25]. A **run** (``/run/beamOn N``) contains :math:`N`
**events**; an event starts with the primary particle(s) from your
generator; every particle (primary or secondary) is a **track** taken
from a stack; each track advances in **steps**. At each step, every
physics process that applies to the particle proposes a distance to its
next interaction — sampled from its cross section exactly as in Eq.
(1.3) — and the shortest proposal, or the distance to the next volume
boundary, wins. The particle moves, the winning process acts (elastic
scatter, capture, fission…), secondaries are pushed on the stack, and
your stepping action is called. When the stack is empty the event ends;
when all events are done, your run action writes the results.

.. figure:: media/rId195.png
   :width: 4.2in

   How Geant4 processes a calculation: run, event, track and step, with    the user hooks.

**Typical commands in a macro.** ``/run/initialize`` (build geometry and
physics), ``/run/beamOn 1000000`` (start), ``/random/setSeeds 1 2``
(reproducibility), ``/vis/open`` … (visualisation),
``/control/execute file.mac``. Our application adds
``/nsrc/problem A|B``.

**What Geant4 does not do.** It has no built-in :math:`k`-eigenvalue
iteration and no automatic tally statistics: the user computes means and
errors (our ``RunAction``). That is why Godiva’s :math:`k_{eff}` is
computed with MCNP, OpenMC or KENO.

7.0.2 MCNP6
~~~~~~~~~~~

**What it is.** MCNP (Monte Carlo N-Particle, Los Alamos) is a
general-purpose, continuous-energy, generalised-geometry transport code
for neutrons, photons, electrons and many other particles [18]. It is
distributed by RSICC under export control.

**How to use it.** You write one text file, the *input deck*: a title
line; **cell cards** (each cell = material, density, a region bounded by
surfaces, importance); a blank line; **surface cards** (planes, spheres,
macrobodies such as ``RPP``); a blank line; **data cards** (``MODE``,
materials ``M``, thermal tables ``MT``, source ``SDEF`` or ``KCODE``,
tallies ``F1…F8``, ``NPS``). Section 7.3 explains every card of our two
decks.

**How to run it.**

::

   mcnp6 i=cf252_shield.i              # serial
   mcnp6 i=cf252_shield.i tasks 8      # 8 OpenMP threads
   mpirun -np 64 mcnp6.mpi i=godiva.i  # MPI on a cluster
   mcnp6 ip i=godiva.i                 # plot the geometry before running
   mcnp6 c runtpe=runtpe               # continue an interrupted run

The run produces an output file ``outp`` and a continue-run file
``runtpe`` (plus ``mctal`` for tallies in machine-readable form and
``meshtal`` for mesh tallies) [18].

**How MCNP processes a calculation.** After reading and checking the
input and loading the ACE data tables listed in ``xsdir``, MCNP runs
*histories*: sample a source particle; sample the distance to collision
and compare it with the distance to the next surface; at a surface,
enter the next cell (applying importance splitting or roulette); at a
collision, choose the nuclide, the reaction and the outgoing energy and
direction; score tallies; continue until the particle is absorbed,
escapes or is killed. In a ``KCODE`` run the histories are grouped into
cycles exactly as in our ``mc_keff`` (Chapter 1): fission sites of one
cycle are the source of the next, inactive cycles are skipped, and
:math:`k` is averaged over the active ones.

.. figure:: media/rId199.png
   :width: 3.85in

   How MCNP processes a calculation.

**How to read the output.** Check, in this order: (1) warnings and fatal
errors at the top; (2) for ``KCODE``, the Shannon entropy and the final
:math:`k_{eff}` with its confidence intervals; (3) for each tally, the
**ten statistical checks** (relative error, VOV, figure-of-merit
stability, slope of the score tail — Chapter 6); only tallies that pass
them should be reported.

7.0.3 OpenMC
~~~~~~~~~~~~

**What it is.** OpenMC is an open-source Monte Carlo code for neutron
and photon transport, developed at MIT and Argonne [14]. The core is
C++; the user interface is a Python package (``openmc``) that builds the
model, runs the code and reads the results.

**How to install it.** The simplest route is conda-forge [26]:

::

   conda create --name openmc-env openmc
   conda activate openmc-env
   export OPENMC_CROSS_SECTIONS=/path/to/endfb-vii.1-hdf5/cross_sections.xml

OpenMC finds its nuclear data through a ``cross_sections.xml`` file
named either in ``settings.xml`` or in the ``OPENMC_CROSS_SECTIONS``
environment variable [26]; forgetting it is the most common first error.

**The main Python objects.**

+--------------------------------------------+-----------------------------+
| **Object**                                 | **What it describes**       |
+============================================+=============================+
| ``openmc.Material``                        | nuclides/elements, density, |
|                                            | :math:`S(\alpha,\beta)`     |
|                                            | tables                      |
+--------------------------------------------+-----------------------------+
| ``openmc.Sphere``, ``openmc.Plane``,       | surfaces; ``-s`` / ``+s``   |
| ``openmc.model.RectangularParallelepiped`` | give the inside / outside   |
| …                                          | half-spaces                 |
+--------------------------------------------+-----------------------------+
| ``openmc.Cell``, ``openmc.Universe``,      | regions filled with         |
| ``openmc.Geometry``                        | materials                   |
+--------------------------------------------+-----------------------------+
| ``openmc.Settings``                        | run mode                    |
|                                            | (``'fixed source'`` or      |
|                                            | ``'eigenvalue'``),          |
|                                            | particles, batches,         |
|                                            | inactive batches, source    |
+--------------------------------------------+-----------------------------+
| ``openmc.IndependentSource`` +             | where, in which direction,  |
| ``openmc.stats.*``                         | at what energy particles    |
|                                            | are born                    |
+--------------------------------------------+-----------------------------+
| ``openmc.Tally`` with filters              | what to count               |
| (``CellFilter``, ``EnergyFilter``,         |                             |
| ``MeshFilter``) and scores (``'flux'``,    |                             |
| ``'(n,p)'``, ``'fission'``\ …)             |                             |
+--------------------------------------------+-----------------------------+
| ``openmc.Model``                           | bundles everything;         |
|                                            | ``export_to_model_xml()``,  |
|                                            | ``run()``                   |
+--------------------------------------------+-----------------------------+
| ``openmc.StatePoint``                      | reads the results file      |
+--------------------------------------------+-----------------------------+

**How OpenMC processes a calculation.** The Python script writes XML;
the ``openmc`` executable reads it, loads the HDF5 data, and loops over
**batches** and, inside each batch, over **particles** (in parallel with
threads and MPI). Each particle is transported exactly as in MCNP;
tallies accumulate; at the end of a batch OpenMC updates :math:`k` and
the Shannon entropy (eigenvalue mode) and the batch statistics of every
tally. Results are written to ``statepoint.N.h5`` and read back in
Python.

.. figure:: media/rId203.png
   :width: 3.61667in

   How OpenMC processes a calculation.

**How to run our model.** ``python3 build_models.py godiva --run``
builds the model, runs OpenMC and prints the detector table (Section
7.2).

7.0.4 SCALE
~~~~~~~~~~~

**What it is.** SCALE (Oak Ridge National Laboratory) is a *suite* of
verified and validated tools for criticality safety, reactor physics,
radiation shielding, source-term characterisation and
sensitivity/uncertainty analysis [19]. It contains **both** families of
Chapter 8: Monte Carlo codes (KENO V.a, KENO-VI, Monaco, Shift) and
deterministic codes (XSDRNPM 1-D :math:`S_{N}`, Denovo 3-D
:math:`S_{N}`, Polaris lattice code).

**How it is organised.** You do not call a single code; you call a
**sequence** — a chain of modules run in order. The first line of the
input names it (``=csas6``, ``=csas1``, ``=mavric``, ``=t-depl`` …).
Typical sequences used here:

+--------------+----------------+---------------+----------------------------+
| **Sequence** | **Modules      | **Method**    | **Our input**              |
|              | called**       |               |                            |
+==============+================+===============+============================+
| CSAS6        | XSProc →       | Monte Carlo   | ``godiva_csas6.inp``       |
|              | KENO-VI        | :math:`k` (CE |                            |
|              |                | or            |                            |
|              |                | multigroup)   |                            |
+--------------+----------------+---------------+----------------------------+
| CSAS1        | XSProc →       | 1-D           | ``godiva_csas1_xsdrn.inp`` |
|              | XSDRNPM        | deterministic |                            |
|              |                | :math:`S_{N}` |                            |
+--------------+----------------+---------------+----------------------------+
| MAVRIC       | XSProc →       | hybrid fixed  | ``cf252_mavric.inp``       |
|              | Denovo         | source        |                            |
|              | (adjoint       |               |                            |
|              | :math:`S_{N}`) |               |                            |
|              | → CADIS →      |               |                            |
|              | Monaco         |               |                            |
+--------------+----------------+---------------+----------------------------+

**How to run it.** Every SCALE input is run with the runtime driver
``scalerte``, which processes the input, finds each ``=SEQUENCE`` and
calls the relevant modules; alternatively everything can be done from
the Fulcrum graphical interface (input editing with auto-completion,
running, output review, 3-D plots) [19], [27]:

::

   scalerte godiva_csas6.inp              # creates godiva_csas6.out
   scalerte -m -T /scratch/tmp file.inp   # keep temporary files in a chosen directory

**How SCALE processes a calculation.** ``scalerte`` starts the sequence.
**XSProc** first turns the composition block into number densities and —
for multigroup calculations — performs **resonance self-shielding**: the
problem-dependent version of the Bondarenko and NR/WR treatment of
Chapter 4. The transport module then runs (KENO-VI tracks neutrons
generation by generation; XSDRNPM sweeps the :math:`S_{N}` equations;
MAVRIC first solves an adjoint :math:`S_{N}` problem with Denovo to
build importance maps, then runs Monaco). Results go to ``input.out``,
with additional data files for plotting in Fulcrum.

.. figure:: media/rId207.png
   :width: 3.85in

   How SCALE processes a calculation: the runtime driver, XSProc and the    transport modules.

7.0.5 Which code for which task — and how they relate to our small codes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

+-------------------+-------------------+-------------------+
| **Task**          | **Our course      | **Production      |
|                   | code**            | code(s)**         |
+===================+===================+===================+
| :math:`k_{eff}`   | ``mc_keff`` (Ch.  | MCNP ``KCODE``,   |
| of a bare system  | 1), ``sn_slab``,  | OpenMC            |
|                   | ``diff1d`` (Ch.   | eigenvalue, SCALE |
|                   | 2)                | CSAS6 (MC),       |
|                   |                   | CSAS1/XSDRNPM     |
|                   |                   | (deterministic)   |
+-------------------+-------------------+-------------------+
| Detector response | ``mc_fixed`` (Ch. | MCNP ``SDEF`` +   |
| to a source       | 1)                | F4/F5, OpenMC     |
|                   |                   | fixed source,     |
|                   |                   | Geant4, MAVRIC    |
+-------------------+-------------------+-------------------+
| Resonance         | ``resonance``     | SCALE XSProc;     |
| self-shielding    | (Ch. 4)           | MCNP/OpenMC treat |
|                   |                   | it exactly in     |
|                   |                   | continuous energy |
+-------------------+-------------------+-------------------+
| Deep penetration  | implicit capture  | MCNP weight       |
|                   | (Ch. 1)           | windows, MAVRIC   |
|                   |                   | CADIS             |
+-------------------+-------------------+-------------------+
| Source            | Shannon entropy   | MCNP ``HSRC``,    |
| convergence       | in ``mc_keff``    | OpenMC            |
| checks            |                   | ``entropy_mesh``, |
|                   |                   | KENO              |
+-------------------+-------------------+-------------------+

**Key points to remember.** (1) Geant4 is a toolkit you program; MCNP,
OpenMC and SCALE are programs you feed an input. (2) All four sample
random walks with exactly the algorithms of Chapter 1. (3) Always check
the geometry by plotting it first, and check the statistical diagnostics
before quoting a number. (4) Only MCNP, OpenMC and SCALE compute
:math:`k_{eff}`; SCALE additionally offers deterministic and hybrid
methods in the same package.

7.1 The two problems
--------------------

Both problems use the same fifteen detectors: He-3 spheres of radius 2
cm filled to 4 atm at 293 K (atom density :math:`1.0014 \times 10^{- 4}`
b\ :math:`^{- 1}`\ cm\ :math:`^{- 1}`), centred in the :math:`z = 0`
plane at distances :math:`R = 25`, 50, 100 cm from the origin and at
angles
:math:`\theta = 0{^\circ},45{^\circ},90{^\circ},135{^\circ},180{^\circ}`
measured from the :math:`+ x` axis. The detector response is the
He-3(n,p) reaction rate (MT 103),
:math:`\int\Sigma_{n,p}(E)\phi(E)\, dV`, per source neutron.

**Problem A — Cf-252 in a lead-shielded polyethylene block.** A point
Cf-252 spontaneous-fission source at the origin, with the Watt spectrum
:math:`f(E) \propto e^{- E/a}\sinh\sqrt{bE}`, :math:`a = 1.025` MeV,
:math:`b = 2.926` MeV\ :math:`^{- 1}` [VERIFY: MCNP default Watt
parameters for Cf-252 spontaneous fission; the Watt-fit evaluation of
Cf-252 is Fröhner [16]], sits inside a polyethylene cube
(CH\ :math:`_{2}`, 0.95 g cm\ :math:`^{- 3}`, H bound in polyethylene:
thermal scattering law :math:`S(\alpha,\beta)`) of side 30 cm; a 5 cm
lead slab (11.35 g cm\ :math:`^{- 3}`) covers the :math:`+ x` face. The
room is dry air out to 200 cm. Physics content: moderation in hydrogen,
thermalisation, fast-neutron attenuation and scattering in lead, angular
anisotropy of the leakage, :math:`1/R^{2}` geometric fall-off modified
by air scattering.

**Problem B — Godiva.** A bare sphere of highly enriched uranium metal
(ICSBEP HEU-MET-FAST-001 [17]): radius 8.7407 cm, atom densities U-234
:math:`4.9184 \times 10^{- 4}`, U-235 :math:`4.4994 \times 10^{- 2}`,
U-238 :math:`2.4984 \times 10^{- 3}`
b\ :math:`^{- 1}`\ cm\ :math:`^{- 1}` [VERIFY radius and densities
against the current ICSBEP handbook; another evaluation quotes 8.7404
cm], benchmark :math:`k_{eff} = 1.0000 \pm 0.0010` [VERIFY]. The
detectors are in vacuum. Physics content: fast fission chain,
:math:`k`-eigenvalue, fission spectrum leakage. The one-group sphere
Ua-1-0-SP of Chapters 1–2 is a “one-group Godiva”.

.. figure:: media/rId213.png
   :width: 5.54167in

   Geometry of the two problems in the :math:`z = 0` plane (detectors    drawn enlarged).

**Status of the inputs.** None of the four production codes could be run
in the authoring environment (MCNP and SCALE are licence-controlled;
Geant4 and OpenMC, with their nuclear data, were not installed). The
inputs below are complete and annotated but **untested**; they are to be
run by a licensed user, and Section 7.6 lists the results they must
reproduce. Lines whose keyword syntax could not be checked against the
current manual are marked [VERIFY].

7.2 OpenMC (Python API) [14]
----------------------------

OpenMC builds the model as Python objects and writes XML; the file
``build_models.py`` creates both problems.

+--------------------------------+---------------------------------------------------------------------------------+
| **Function / object**          | **What it does**                                                                |
+================================+=================================================================================+
| ``detector_cells(he3, outer)`` | builds the 15 ``openmc.Sphere`` surfaces and ``openmc.Cell``\ s; appends the    |
|                                | outside half-space of each sphere to the list that defines the surrounding air  |
|                                | / void cell, so that detectors are cut out of it                                |
+--------------------------------+---------------------------------------------------------------------------------+
| ``he3_material()``             | ``openmc.Material`` with nuclide ``He3``, density in atom/b-cm                  |
+--------------------------------+---------------------------------------------------------------------------------+
| ``problem_a()``                | polyethylene (``add_element('H',2)``, ``add_element('C',1)``,                   |
|                                | ``add_s_alpha_beta('c_H_in_CH2')``), lead, air; the cube and slab as            |
|                                | ``RectangularParallelepiped`` regions; ``Settings(run_mode='fixed source')``;   |
|                                | ``IndependentSource`` with ``stats.Point``, ``stats.Isotropic``,                |
|                                | ``stats.Watt(a=1.025e6, b=2.926e-6)`` — **eV units**                            |
+--------------------------------+---------------------------------------------------------------------------------+
| ``problem_b()``                | HEU material with ``set_density('sum')``;                                       |
|                                | ``Settings(run_mode='eigenvalue', particles=10000, batches=300, inactive=50)``; |
|                                | Shannon-entropy mesh over the core for source-convergence checks                |
+--------------------------------+---------------------------------------------------------------------------------+
| ``add_tallies()``              | cell filter on detectors with scores ``flux`` and ``(n,p)``; energy-binned      |
|                                | spectra; a :math:`220 \times 220` mesh tally of the flux in the :math:`z = 0`   |
|                                | plane                                                                           |
+--------------------------------+---------------------------------------------------------------------------------+
| ``report()``                   | reads the statepoint, prints flux, relative error and He-3(n,p) rate for each   |
|                                | :math:`(R,\theta)`, and :math:`k_{eff}`                                         |
+--------------------------------+---------------------------------------------------------------------------------+

**Listing —** ``prod/openmc/build_models.py``

::

   #!/usr/bin/env python3
   """build_models.py -- OpenMC models for Problem A (Cf-252 + PE + Pb) and Problem B (Godiva).

   UNTESTED here (OpenMC + ENDF/B-VII.1 or VIII.0 HDF5 data were not available in the
   authoring environment).  Requires OpenMC >= 0.13 and OPENMC_CROSS_SECTIONS set.

   usage:  python3 build_models.py cf252   ->  writes model XML, then:  openmc
           python3 build_models.py godiva
           python3 build_models.py cf252 --run   (runs and prints the detector table)
   """
   import math
   import sys
   import openmc

   ANGLES = (0, 45, 90, 135, 180)          # degrees from +x, in the x-y plane
   RADII = (25.0, 50.0, 100.0)             # cm
   R_DET = 2.0                             # detector sphere radius, cm
   HE3_DENS = 1.0014e-4                    # atoms/b-cm  (4 atm at 293 K)


   def detector_cells(he3, outer_regions):
       """Create 15 He-3 detector spheres; return (cells, list of (R, theta, cell))."""
       cells, info = [], []
       for R in RADII:
           for th in ANGLES:
               x, y = R * math.cos(math.radians(th)), R * math.sin(math.radians(th))
               s = openmc.Sphere(x0=x, y0=y, z0=0.0, r=R_DET)
               c = openmc.Cell(name=f'det_R{R:g}_th{th}', fill=he3, region=-s)
               cells.append(c)
               info.append((R, th, c))
               outer_regions.append(+s)
       return cells, info


   def he3_material():
       m = openmc.Material(name='He-3 fill gas 4 atm')
       m.add_nuclide('He3', 1.0)
       m.set_density('atom/b-cm', HE3_DENS)
       return m


   def problem_a():
       pe = openmc.Material(name='polyethylene')
       pe.add_element('H', 2.0); pe.add_element('C', 1.0)
       pe.set_density('g/cm3', 0.95)
       pe.add_s_alpha_beta('c_H_in_CH2')                 # thermal scattering law
       pb = openmc.Material(name='lead')
       pb.add_element('Pb', 1.0); pb.set_density('g/cm3', 11.35)
       air = openmc.Material(name='dry air')
       air.add_element('N', 0.7553, 'wo'); air.add_element('O', 0.2318, 'wo')
       air.add_element('Ar', 0.0129, 'wo'); air.set_density('g/cm3', 1.205e-3)
       he3 = he3_material()

       block = openmc.model.RectangularParallelepiped(-15, 15, -15, 15, -15, 15)
       shield = openmc.model.RectangularParallelepiped(15, 20, -15, 15, -15, 15)
       world = openmc.Sphere(r=200.0, boundary_type='vacuum')
       c_pe = openmc.Cell(name='PE block', fill=pe, region=-block)
       c_pb = openmc.Cell(name='Pb shield', fill=pb, region=-shield)
       air_region = [-world, +block, +shield]
       dets, info = detector_cells(he3, air_region)
       c_air = openmc.Cell(name='room air', fill=air, region=openmc.Intersection(air_region))
       geom = openmc.Geometry([c_pe, c_pb, c_air] + dets)

       st = openmc.Settings()
       st.run_mode = 'fixed source'
       st.particles = 1_000_000
       st.batches = 100
       src = openmc.IndependentSource()                  # openmc.Source in OpenMC < 0.14
       src.space = openmc.stats.Point((0.0, 0.0, 0.0))
       src.angle = openmc.stats.Isotropic()
       src.energy = openmc.stats.Watt(a=1.025e6, b=2.926e-6)   # eV and 1/eV
       st.source = src
       return openmc.Model(geom, openmc.Materials([pe, pb, air, he3]), st), info


   def problem_b():
       heu = openmc.Material(name='Godiva HEU')
       heu.add_nuclide('U234', 4.9184e-4); heu.add_nuclide('U235', 4.4994e-2)
       heu.add_nuclide('U238', 2.4984e-3)
       heu.set_density('sum')                             # density = sum of atom densities
       he3 = he3_material()
       core = openmc.Sphere(r=8.7407)
       world = openmc.Sphere(r=200.0, boundary_type='vacuum')
       c_core = openmc.Cell(name='HEU sphere', fill=heu, region=-core)
       void_region = [-world, +core]
       dets, info = detector_cells(he3, void_region)
       c_void = openmc.Cell(name='vacuum', region=openmc.Intersection(void_region))
       geom = openmc.Geometry([c_core, c_void] + dets)
       st = openmc.Settings()
       st.run_mode = 'eigenvalue'
       st.particles, st.batches, st.inactive = 10000, 300, 50
       st.source = openmc.IndependentSource(space=openmc.stats.Point((0, 0, 0)))
       st.entropy_mesh = openmc.RegularMesh.from_domain(c_core, dimension=(8, 8, 8))  # source diagnostics
       return openmc.Model(geom, openmc.Materials([heu, he3]), st), info


   def add_tallies(model, info, leak_surface=None):
       tl = openmc.Tallies()
       t = openmc.Tally(name='detectors')
       t.filters = [openmc.CellFilter([c for _, _, c in info])]
       t.scores = ['flux', '(n,p)']                       # (n,p) on He-3 = detector response
       tl.append(t)
       ts = openmc.Tally(name='detector spectra')
       ts.filters = [openmc.CellFilter([c for _, _, c in info]),
                     openmc.EnergyFilter([1e-5, 1e-2, 1e-1, 1, 10, 1e2, 1e3, 1e4, 1e5, 5e5, 1e6, 2e6, 5e6, 2e7])]
       ts.scores = ['flux']
       tl.append(ts)
       mesh = openmc.RegularMesh()
       mesh.lower_left, mesh.upper_right, mesh.dimension = (-110, -110, -1), (110, 110, 1), (220, 220, 1)
       tm = openmc.Tally(name='flux map z=0')
       tm.filters = [openmc.MeshFilter(mesh)]
       tm.scores = ['flux']
       tl.append(tm)
       model.tallies = tl


   def report(sp_file, info):
       sp = openmc.StatePoint(sp_file)
       t = sp.get_tally(name='detectors')
       flux = t.get_values(scores=['flux']).ravel()
       fsd = t.get_values(scores=['flux'], value='std_dev').ravel()
       rr = t.get_values(scores=['(n,p)']).ravel()
       print(' R[cm] theta  flux/src (cm^-2 per cm^3 vol.)   rel.err   He3(n,p)/src')
       for (R, th, _), f, s, r in zip(info, flux, fsd, rr):
           print(f'{R:6.0f} {th:5d}  {f:14.5e}  {s / f if f else 0:8.4f}  {r:12.5e}')
       if sp.run_mode == 'eigenvalue':
           print('k_eff =', sp.keff)


   if __name__ == '__main__':
       which = sys.argv[1]
       model, info = problem_a() if which == 'cf252' else problem_b()
       add_tallies(model, info)
       model.export_to_model_xml() if hasattr(model, 'export_to_model_xml') else model.export_to_xml()
       if '--run' in sys.argv:
           sp = model.run()
           report(sp, info)

7.3 MCNP6 [18]
--------------

An MCNP input consists of a title card, the cell cards, a blank line,
the surface cards, a blank line and the data cards. Reading the Problem
A input card by card:

- **Cell cards** ``j m d geom imp:n=1``: cell number, material number,
  density (negative = g cm\ :math:`^{- 3}`, positive = atoms
  b\ :math:`^{- 1}`\ cm\ :math:`^{- 1}`), geometry as a Boolean of
  signed surfaces (``-1`` = inside surface 1), importance. Cell 30 (air)
  is *inside* the outer sphere 99 and *outside* everything else; cell 31
  (importance 0) is the graveyard that kills escaping neutrons.
- **Surface cards**: ``RPP xmin xmax ymin ymax zmin zmax`` (box
  macrobody), ``SPH x y z r``, ``SO r`` (sphere at the origin).
- ``MODE N`` — neutron transport only.
- ``SDEF POS=0 0 0 ERG=D1`` with ``SP1 -3 1.025 2.926`` — point source
  with the built-in Watt function (function −3, parameters :math:`a`,
  :math:`b`).
- ``M1 1001.80c 2 6000.80c 1`` and ``MT1 poly.20t`` — polyethylene and
  its :math:`S(\alpha,\beta)` table; **omitting the MT card is the most
  common error in moderated problems** (Section 7.7).
- ``F4:N`` **+** ``FM4 (-1 3 103)`` — cell-averaged flux in the 15
  detectors multiplied by the atom density of the cell (``-1``) and by
  the cross section of material 3 for reaction 103 (n,p): reactions
  cm\ :math:`^{- 3}` per source neutron.
- ``F14:N`` **+** ``E14`` — energy-binned detector flux.
- ``F25:N x y z R0`` — point detectors at the 15 detector centres
  (next-event estimator), an independent estimate of the same flux.
- ``NPS 1e8`` — histories.

The Godiva input replaces the source by ``KCODE 10000 1.0 50 300`` (10
000 neutrons per cycle, initial guess 1.0, 50 inactive of 300 cycles)
and ``KSRC`` (initial source points), and adds an ``F1`` surface current
with energy bins for the leakage spectrum.

**Listing —** ``prod/mcnp/cf252_shield.i``

::

   Cf-252 point source in a polyethylene block with a Pb shield; He-3 detectors
   c =====================================================================
   c  Problem A of Chapter 3 (lecture notes).  MCNP6.2 input.  UNTESTED here:
   c  to be run by a licensed user.  All tallies are per source neutron.
   c  Geometry: PE cube 30x30x30 cm centred at origin; Pb slab 5 cm on +x face
   c  15 He-3 detector spheres (r = 2 cm, 4 atm) at theta = 0,45,90,135,180 deg
   c  (theta measured from +x in the x-y plane) and R = 25, 50, 100 cm.
   c =====================================================================
   c ---------------- CELL CARDS -----------------------------------------
   c  cell mat  density      geometry                       importance
   1     1   -0.95        -1                         imp:n=1   $ polyethylene
   2     2   -11.35       -2                         imp:n=1   $ lead shield
   11    3    1.0014e-4  -11                         imp:n=1   $ det R=25  th=0
   12    3    1.0014e-4  -12                         imp:n=1   $ det R=25  th=45
   13    3    1.0014e-4  -13                         imp:n=1   $ det R=25  th=90
   14    3    1.0014e-4  -14                         imp:n=1   $ det R=25  th=135
   15    3    1.0014e-4  -15                         imp:n=1   $ det R=25  th=180
   16    3    1.0014e-4  -16                         imp:n=1   $ det R=50  th=0
   17    3    1.0014e-4  -17                         imp:n=1   $ det R=50  th=45
   18    3    1.0014e-4  -18                         imp:n=1   $ det R=50  th=90
   19    3    1.0014e-4  -19                         imp:n=1   $ det R=50  th=135
   20    3    1.0014e-4  -20                         imp:n=1   $ det R=50  th=180
   21    3    1.0014e-4  -21                         imp:n=1   $ det R=100 th=0
   22    3    1.0014e-4  -22                         imp:n=1   $ det R=100 th=45
   23    3    1.0014e-4  -23                         imp:n=1   $ det R=100 th=90
   24    3    1.0014e-4  -24                         imp:n=1   $ det R=100 th=135
   25    3    1.0014e-4  -25                         imp:n=1   $ det R=100 th=180
   30    4   -1.205e-3   -99 1 2 11 12 13 14 15 16 17 18 19 20 &
                          21 22 23 24 25              imp:n=1   $ room air
   31    0                99                          imp:n=0   $ graveyard

   c ---------------- SURFACE CARDS --------------------------------------
   1   RPP -15 15  -15 15  -15 15                    $ PE block
   2   RPP  15 20  -15 15  -15 15                    $ Pb slab on +x face
   11  SPH   25.0      0.0     0  2.0
   12  SPH   17.6777  17.6777  0  2.0
   13  SPH    0.0     25.0     0  2.0
   14  SPH  -17.6777  17.6777  0  2.0
   15  SPH  -25.0      0.0     0  2.0
   16  SPH   50.0      0.0     0  2.0
   17  SPH   35.3553  35.3553  0  2.0
   18  SPH    0.0     50.0     0  2.0
   19  SPH  -35.3553  35.3553  0  2.0
   20  SPH  -50.0      0.0     0  2.0
   21  SPH  100.0      0.0     0  2.0
   22  SPH   70.7107  70.7107  0  2.0
   23  SPH    0.0    100.0     0  2.0
   24  SPH  -70.7107  70.7107  0  2.0
   25  SPH -100.0      0.0     0  2.0
   99  SO  200                                        $ outer boundary

   c ---------------- DATA CARDS -----------------------------------------
   MODE N
   c --- source: Cf-252 spontaneous-fission Watt spectrum, a = 1.025 MeV, b = 2.926 /MeV
   SDEF  POS=0 0 0  ERG=D1  PAR=1
   SP1   -3  1.025  2.926
   c --- materials (ENDF/B-VII.1, 293.6 K libraries '.80c')
   M1    1001.80c  2   6000.80c  1                  $ polyethylene (CH2)n
   MT1   poly.20t                                   $ S(alpha,beta) H in CH2
   M2    82204.80c 0.014  82206.80c 0.241  82207.80c 0.221  82208.80c 0.524
   M3    2003.80c  1                                $ He-3 fill gas
   M4    7014.80c -0.7553  8016.80c -0.2318  18040.80c -0.0129   $ dry air
   c --- tallies
   F4:N  11 12 13 14 15 16 17 18 19 20 21 22 23 24 25   $ cell flux in detectors
   FM4   (-1 3 103)                                  $ x atom density x sigma(n,p): reactions/cm3
   F14:N 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25   $ plain cell flux
   E14   1e-9 1e-8 1e-7 1e-6 1e-5 1e-4 1e-3 1e-2 0.1 0.5 1 2 5 10 20
   F25:N  25 0 0 0   17.6777 17.6777 0 0   0 25 0 0   -17.6777 17.6777 0 0  &
          -25 0 0 0  50 0 0 0   35.3553 35.3553 0 0   0 50 0 0              &
          -35.3553 35.3553 0 0   -50 0 0 0   100 0 0 0  70.7107 70.7107 0 0 &
          0 100 0 0  -70.7107 70.7107 0 0  -100 0 0 0                       $ point detectors
   FC25  next-event point-detector flux at the 15 detector centres (no detector material)
   c --- run control
   NPS   1e8
   PRDMP 2j 1
   PRINT

**Listing —** ``prod/mcnp/godiva.i``

::

   Godiva: bare HEU metal sphere (ICSBEP HEU-MET-FAST-001); leakage detectors
   c =====================================================================
   c  Problem B of Chapter 3.  MCNP6.2 input.  UNTESTED here (licensed code).
   c  Benchmark model: R = 8.7407 cm, atom densities from the ICSBEP evaluation
   c  [VERIFY radius and densities against the current ICSBEP handbook;
   c   IRDFF-II quotes R = 8.7404 cm].  Benchmark k_eff = 1.0000 +/- 0.0010.
   c  Detectors as in Problem A, but in vacuum.  Spherical symmetry => all five
   c  angles at one radius must agree within statistics (built-in verification).
   c  KCODE tallies are normalised per fission-source neutron.
   c =====================================================================
   1     1   4.798424e-2  -1                          imp:n=1   $ HEU sphere
   11    3   1.0014e-4   -11                          imp:n=1
   12    3   1.0014e-4   -12                          imp:n=1
   13    3   1.0014e-4   -13                          imp:n=1
   14    3   1.0014e-4   -14                          imp:n=1
   15    3   1.0014e-4   -15                          imp:n=1
   16    3   1.0014e-4   -16                          imp:n=1
   17    3   1.0014e-4   -17                          imp:n=1
   18    3   1.0014e-4   -18                          imp:n=1
   19    3   1.0014e-4   -19                          imp:n=1
   20    3   1.0014e-4   -20                          imp:n=1
   21    3   1.0014e-4   -21                          imp:n=1
   22    3   1.0014e-4   -22                          imp:n=1
   23    3   1.0014e-4   -23                          imp:n=1
   24    3   1.0014e-4   -24                          imp:n=1
   25    3   1.0014e-4   -25                          imp:n=1
   30    0              -99 1 11 12 13 14 15 16 17 18 19 20 &
                         21 22 23 24 25                imp:n=1   $ vacuum
   31    0               99                            imp:n=0

   1   SO   8.7407
   11  SPH   25.0      0.0     0  2.0
   12  SPH   17.6777  17.6777  0  2.0
   13  SPH    0.0     25.0     0  2.0
   14  SPH  -17.6777  17.6777  0  2.0
   15  SPH  -25.0      0.0     0  2.0
   16  SPH   50.0      0.0     0  2.0
   17  SPH   35.3553  35.3553  0  2.0
   18  SPH    0.0     50.0     0  2.0
   19  SPH  -35.3553  35.3553  0  2.0
   20  SPH  -50.0      0.0     0  2.0
   21  SPH  100.0      0.0     0  2.0
   22  SPH   70.7107  70.7107  0  2.0
   23  SPH    0.0    100.0     0  2.0
   24  SPH  -70.7107  70.7107  0  2.0
   25  SPH -100.0      0.0     0  2.0
   99  SO  200

   MODE N
   KCODE 10000 1.0 50 300                 $ histories/cycle, k guess, inactive, total cycles
   KSRC  0 0 0  3 0 0  -3 0 0  0 3 0  0 -3 0  0 0 3  0 0 -3
   M1    92234.80c 4.9184e-4  92235.80c 4.4994e-2  92238.80c 2.4984e-3
   M3    2003.80c  1
   F1:N  1                                 $ leakage current through the sphere surface
   E1    1e-3 0.01 0.1 0.5 1 2 3 5 10 20
   F4:N  11 12 13 14 15 16 17 18 19 20 21 22 23 24 25
   FM4   (-1 3 103)
   F14:N 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25
   F25:N  25 0 0 0   17.6777 17.6777 0 0   0 25 0 0   -17.6777 17.6777 0 0  &
          -25 0 0 0  50 0 0 0   35.3553 35.3553 0 0   0 50 0 0              &
          -35.3553 35.3553 0 0   -50 0 0 0   100 0 0 0  70.7107 70.7107 0 0 &
          0 100 0 0  -70.7107 70.7107 0 0  -100 0 0 0
   PRINT

7.4 Geant4 [15]
---------------

Geant4 is a C++ toolkit, not a program: the user writes the classes
below and links them with the toolkit. It is a *fixed-source* code; it
has no built-in :math:`k`-eigenvalue iteration.

+-------------------------------------------------+----------------------------------------------------+--------------------------------------------+
| **File / class**                                | **Role**                                           | **Key calls**                              |
+=================================================+====================================================+============================================+
| ``nsrc.cc`` — ``main()``                        | creates the run manager, registers the user        | ``G4RunManagerFactory::CreateRunManager``, |
|                                                 | classes, executes a macro                          | ``QGSP_BIC_HP`` (high-precision neutron    |
|                                                 |                                                    | data below 20 MeV), ``G4ThermalNeutrons``  |
|                                                 |                                                    | (thermal scattering for ``TS_`` elements)  |
|                                                 |                                                    | [VERIFY availability in your version]      |
+-------------------------------------------------+----------------------------------------------------+--------------------------------------------+
| ``DetectorConstruction::Construct()``           | materials and geometry for Problem A or B (UI      | He-3 gas built from a ``G4Isotope`` at 4   |
|                                                 | command ``/nsrc/problem A|B``)                     | atm; polyethylene with element             |
|                                                 |                                                    | ``TS_H_of_Polyethylene``; ``G4_Pb``;       |
|                                                 |                                                    | Godiva uranium from isotopic atom          |
|                                                 |                                                    | fractions, density from                    |
|                                                 |                                                    | :math:`\sum N_{i}A_{i}/N_{A}`; 15          |
|                                                 |                                                    | ``G4Orb`` detectors placed with            |
|                                                 |                                                    | ``G4PVPlacement``                          |
+-------------------------------------------------+----------------------------------------------------+--------------------------------------------+
| ``PrimaryGeneratorAction::GeneratePrimaries()`` | one source neutron per event: isotropic direction; | ``G4ParticleGun``                          |
|                                                 | Watt energy by rejection (``SampleWatt``, verified |                                            |
|                                                 | in Section 1.1); Godiva: uniform position in the   |                                            |
|                                                 | sphere                                             |                                            |
+-------------------------------------------------+----------------------------------------------------+--------------------------------------------+
| ``SteppingAction::UserSteppingAction()``        | scoring: adds the step length inside detector      | ``G4Step::GetStepLength``,                 |
|                                                 | :math:`i` to a **track-length estimator**; counts  | ``GetProcessDefinedStep``                  |
|                                                 | He-3 reactions; for Godiva counts neutrons         |                                            |
|                                                 | produced by ``nFission``                           |                                            |
+-------------------------------------------------+----------------------------------------------------+--------------------------------------------+
| ``RunAction::EndOfRunAction()``                 | converts sums to flux per source neutron,          | —                                          |
|                                                 | :math:`\phi_{i} = \sum\ell/\left( V_{i}N \right)`, |                                            |
|                                                 | writes ``nsrc_problemA.csv``                       |                                            |
+-------------------------------------------------+----------------------------------------------------+--------------------------------------------+
| ``runA.mac``, ``runB.mac``                      | select the problem, initialise, seed, ``beamOn``   | ``/nsrc/problem``, ``/run/beamOn``         |
+-------------------------------------------------+----------------------------------------------------+--------------------------------------------+

For Godiva the Geant4 output “fission neutrons per source neutron” is
the **first-generation multiplication** :math:`k_{1}` for a
Watt-spectrum source spread uniformly in the sphere — *not* the
fundamental-mode :math:`k_{eff}`, because the source is not iterated to
the fission eigen-distribution (Section 7.7). The full sources are in
Appendix C; the scoring routine is:

::

   void SteppingAction::UserSteppingAction(const G4Step* step)
   {
     if (step->GetTrack()->GetDefinition() != G4Neutron::Definition()) return;
     auto* lv = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetLogicalVolume();
     for (int i = 0; i < 15; ++i)
       if (lv == fDet->detLV[i]) {
         fRun->AddTrackLength(i, step->GetStepLength());          // track-length estimator
         const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
         if (p && p->GetProcessName() == "neutronInelastic") fRun->AddReaction(i);  // He-3(n,p)
         break;
       }
     /* ... count nFission secondaries for Godiva ... */
   }

7.5 SCALE [19]
--------------

SCALE supplies **both** families of methods in one package, which makes
it ideal for Chapter 8:

+----------------------------+-------------------+------------------------------+
| **Input**                  | **Sequence**      | **Method**                   |
+============================+===================+==============================+
| ``godiva_csas6.inp``       | CSAS6 → KENO-VI   | continuous-energy Monte      |
|                            |                   | Carlo :math:`k`-eigenvalue   |
|                            |                   | (``ce_v7.1``);               |
|                            |                   | ``gen=350 npg=10000 nsk=50`` |
+----------------------------+-------------------+------------------------------+
| ``godiva_csas1_xsdrn.inp`` | CSAS1 → XSDRNPM   | **deterministic** 1-D        |
|                            |                   | spherical :math:`S_{16}`,    |
|                            |                   | 252 groups — the same sphere |
|                            |                   | solved with discrete         |
|                            |                   | ordinates                    |
+----------------------------+-------------------+------------------------------+
| ``cf252_mavric.inp``       | MAVRIC = Denovo + | **hybrid**: a 3-D            |
|                            | CADIS + Monaco    | :math:`S_{N}` adjoint        |
|                            |                   | (Denovo) for the hardest     |
|                            |                   | detector builds weight       |
|                            |                   | windows and a biased source  |
|                            |                   | (CADIS [13]); Monaco then    |
|                            |                   | runs multigroup Monte Carlo  |
+----------------------------+-------------------+------------------------------+

Composition lines read
``nuclide mixture 0 atom-density temperature end`` (or
``name mixture den=ρ 1.0 T end``). KENO-VI geometry uses ``sphere``,
``cuboid``, ``media mixture bias regions`` and ``boundary``. In MAVRIC
the ``definitions`` block holds detector ``location``\ s, the He-3 (n,p)
``response``, the Watt ``distribution`` and the Denovo ``gridGeometry``;
``importanceMap`` points the adjoint source at detector 11
(:math:`R = 100` cm, :math:`\theta = 0{^\circ}`, behind the lead), the
deepest-penetration tally.

**Listing —** ``prod/scale/godiva_csas6.inp``

::

   =csas6
   Godiva bare HEU sphere (ICSBEP HEU-MET-FAST-001), KENO-VI continuous energy
   ' -----------------------------------------------------------------------------
   '  Problem B, Chapter 3.  SCALE 6.2/6.3 CSAS6 sequence.  UNTESTED here.
   '  composition entry:  nuclide  mixture  0  atom-density(b^-1 cm^-1)  T(K)  end
   '  gen = total generations, npg = neutrons per generation, nsk = skipped gens
   ' -----------------------------------------------------------------------------
   ce_v7.1
   read composition
     u-234  1  0  4.9184-4  293  end
     u-235  1  0  4.4994-2  293  end
     u-238  1  0  2.4984-3  293  end
   end composition
   read parameter
     gen=350  npg=10000  nsk=50  htm=no
     fdn=yes                        ' print fission densities (source-shape check)
   end parameter
   read geometry
   global unit 1
     sphere 1 8.7407                ' R = 8.7407 cm  [VERIFY vs ICSBEP; IRDFF-II: 8.7404]
     media 1 1 1                    ' mixture 1, bias id 1, region inside sphere 1
     boundary 1
   end geometry
   end data
   end

The MAVRIC and XSDRNPM inputs are listed in Appendix C.

7.6 What the runs must reproduce — a verification checklist
-----------------------------------------------------------

Before believing any detector number, the licensed user should check:

1. **Godiva** :math:`k_{eff}` within about :math:`2\sigma` of
   :math:`1.0000 \pm 0.0010` (benchmark uncertainty [17]) for MCNP,
   OpenMC and KENO-VI with ENDF/B-VII.1 data, and the XSDRNPM
   :math:`S_{16}` value within the group-structure error of the Monte
   Carlo values; monitor the Shannon entropy (OpenMC ``entropy_mesh``,
   MCNP ``HSRC``) for a plateau before the first active cycle.
2. **Spherical symmetry (Problem B).** At each :math:`R` the five
   angular detectors must agree within statistics — a free test of
   geometry, source sampling and tallies.
3. **Inverse-square law (Problem B).** In vacuum the detector flux is
   :math:`\phi(R) \approx P_{L}/\left( 4\pi R^{2} \right)` per fission
   neutron, with :math:`P_{L}` the leakage probability. In the one-group
   model, criticality requires
   :math:`1 - P_{L} = \Sigma_{a}/\left( \nu\Sigma_{f} \right)`,
   i.e. :math:`P_{L} = 0.556`, giving
   :math:`\phi \approx 7.1 \times 10^{- 5}`, :math:`1.8 \times 10^{- 5}`
   and :math:`4.4 \times 10^{- 6}` cm\ :math:`^{- 2}` per fission
   neutron at 25, 50 and 100 cm; the real Godiva should be of the same
   order, and the ratios between radii must be 4 and 16 to within the
   finite-detector correction.
4. **Cell versus point detector (both problems).** F4 and F5 (MCNP), or
   cell flux and the analytic :math:`1/R^{2}` value, must agree within
   statistics.
5. **Problem A anisotropy.** The fast flux at :math:`\theta = 0{^\circ}`
   (through lead) differs from :math:`180{^\circ}` (through 15 cm of
   bare polyethylene); the 45° and 135° detectors see the block corners,
   i.e. longer hydrogen paths (:math:`15\sqrt{2}` cm) and a softer
   spectrum. Thermal-group flux must be sensitive to the
   :math:`S(\alpha,\beta)` table — run once without it to see how large
   the error is.
6. **Code-to-code agreement.** MCNP, OpenMC, Geant4 and MAVRIC for
   Problem A should agree within combined statistics plus the spread
   expected from different data libraries and thermal-scattering
   treatments (typically a few per cent for the thermal He-3 response);
   the FOM of MAVRIC for detector 11 should be orders of magnitude above
   analog MCNP.

A blank result table (to be filled by the licensed user) is provided in
Exercise 7.1.

7.7 Pitfalls specific to production codes
-----------------------------------------

- **Units.** OpenMC uses eV for the Watt parameters
  (:math:`a = 1.025 \times 10^{6}` eV, :math:`b = 2.926 \times 10^{- 6}`
  eV\ :math:`^{- 1}`), MCNP and SCALE use MeV; a unit error moves the
  source spectrum by a factor of :math:`10^{6}` and the code still runs.
- **Density sign in MCNP** (negative = g cm\ :math:`^{- 3}`, positive =
  atoms b\ :math:`^{- 1}`\ cm\ :math:`^{- 1}`).
- **Missing thermal scattering laws** (``MT poly.20t``, ``c_H_in_CH2``,
  ``TS_H_of_Polyethylene``): free-gas hydrogen over-predicts thermal
  up-scattering and distorts the He-3 response.
- **Library mixing** (e.g. ENDF/B-VII.1 ``.80c`` with VIII.0
  :math:`S(\alpha,\beta)` tables) — keep one evaluation throughout.
- **Point detectors near scatterers** have unbounded variance — use an
  exclusion radius :math:`R_{0}` or cell tallies.
- **Geant4 is not a criticality code**: the “\ :math:`k`\ ” from one
  generation depends on the assumed starting source; use
  MCNP/OpenMC/KENO for :math:`k_{eff}`.
- **Detectors perturb each other.** 15 He-3 spheres are thin absorbers,
  but a real He-3 tube with polyethylene moderator would not be: each
  geometry must model the actual detector.
- **The deep-penetration detector** (:math:`R = 100` cm behind lead) has
  the lowest FOM: in analog MCNP/OpenMC it may need weight windows;
  MAVRIC/CADIS addresses this automatically (Chapter 8).

7.8 Exercises (solutions in Appendix A)
---------------------------------------

**7.1** Fill the table
:math:`\{ R,\theta\} \times \{\text{MCNP F4, MCNP F25, OpenMC, Geant4, MAVRIC}\}`
for Problem A, with relative errors, and identify every pair of entries
that disagrees by more than :math:`3\sigma`. Propose a reason for each.

**7.2** Convert the per-source-neutron He-3 reaction rate to counts per
second for a 10 µg Cf-252 source, and estimate the counting time for 1%
statistics at :math:`R = 100` cm, :math:`\theta = 0{^\circ}`.

**7.3** Explain why the five angular detectors at one radius must agree
in Problem B but not in Problem A, and what result in Problem B would
indicate a geometry error.

**7.4** Starting Geant4 Godiva with a uniform Watt source gives a
first-generation multiplication :math:`k_{1}`. Explain, using Eq. (1.5),
why :math:`k_{1} \neq k_{eff}` and how one would iterate Geant4
generation by generation to obtain :math:`k_{eff}`.

**7.5** Rewrite the OpenMC source for an AmBe :math:`(\alpha,n)` source
using a tabulated spectrum (``openmc.stats.Tabular``) and identify every
other change needed.

References for Chapter 7
------------------------

[13] Wagner & Haghighat (1998). [14] Romano et al. (2015). [15]
Agostinelli et al. (2003). [16] Fröhner (1990). [17] ICSBEP Handbook,
HEU-MET-FAST-001. [18] MCNP6.2 user manual (LA-UR-17-29981). [19] SCALE
6.3 user manual. [25] Geant4 Book For Application Developers. [26]
OpenMC User’s Guide. [27] ORNL SCALE training material.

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

+-------------------+------------------------------------------------+-----------------------------------+
|                   | **Deterministic (**\ :math:`S_{N}`\ **,        | **Monte Carlo**                   |
|                   | diffusion, CP)**                               |                                   |
+===================+================================================+===================================+
| Error type        | systematic: truncation in angle, space, energy | statistical:                      |
|                   |                                                | :math:`\sigma \propto N^{- 1/2}`; |
|                   |                                                | no truncation in angle, space or  |
|                   |                                                | energy (continuous-energy codes)  |
+-------------------+------------------------------------------------+-----------------------------------+
| Convergence       | :math:`O\left( h^{p} \right)`,                 | :math:`N^{- 0.493}` measured,     |
|                   | :math:`O\left( N^{- q} \right)`: we measured   | :math:`N^{- 1/2}` theory, in      |
|                   | :math:`p = 2.00` (diamond difference), angular | *any* dimension                   |
|                   | :math:`N^{- 2.1}` (Gauss–Legendre) or much     |                                   |
|                   | faster (double-Gauss)                          |                                   |
+-------------------+------------------------------------------------+-----------------------------------+
| Error estimate    | requires mesh / quadrature refinement          | comes free with every tally, *if* |
|                   | (Richardson)                                   | histories are independent         |
|                   |                                                | (Pitfall 2 of Ch. 1 shows when it |
|                   |                                                | is not)                           |
+-------------------+------------------------------------------------+-----------------------------------+
| Characteristic    | ray effects, negative fluxes, model error      | undersampling of rare events,     |
| failure           | (diffusion: 5–11% in :math:`k` for our small   | unconverged source,               |
|                   | systems)                                       | under-estimated σ                 |
+-------------------+------------------------------------------------+-----------------------------------+
| What you get      | the whole                                      | only the quantities tallied       |
|                   | :math:`\psi\left( \mathbf{r},\Omega,E \right)` |                                   |
+-------------------+------------------------------------------------+-----------------------------------+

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

+--------------------+----------------------+-----------------------------+--------------+
| **Method**         | **settings**         | **error in** :math:`k`      | **time (s)** |
+====================+======================+=============================+==============+
| Monte Carlo        | :math:`N = 1000` ×   | :math:`2.2 \times 10^{- 3}` | 0.031        |
|                    | 200 active           | (1σ)                        |              |
+--------------------+----------------------+-----------------------------+--------------+
| Monte Carlo        | :math:`N = 64\, 000` | :math:`3.3 \times 10^{- 4}` | 1.76         |
|                    | × 200 active         | (1σ)                        |              |
+--------------------+----------------------+-----------------------------+--------------+
| :math:`S_{8}`-DG,  |                      | :math:`8.0 \times 10^{- 5}` | 0.003        |
| 40 cells           |                      |                             |              |
+--------------------+----------------------+-----------------------------+--------------+
| :math:`S_{16}`-DG, |                      | :math:`1.9 \times 10^{- 7}` | 0.033        |
| 320 cells          |                      |                             |              |
+--------------------+----------------------+-----------------------------+--------------+
| :math:`S_{32}`-DG, |                      | :math:`5 \times 10^{- 8}`   | 0.13         |
| 640 cells          |                      |                             |              |
+--------------------+----------------------+-----------------------------+--------------+

.. figure:: media/rId228.png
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

+-------------------------+-------------------+---------------------------+
| **Situation**           | **Preferred**     | **Reason (evidence in     |
|                         |                   | these notes)**            |
+=========================+===================+===========================+
| 1-D/2-D lattice cells,  | deterministic     | noiseless, fast, whole    |
| many cases, sensitivity | (CP, MOC,         | solution; Table 2.3,      |
| studies                 | :math:`S_{N}`)    | Section 8.3               |
+-------------------------+-------------------+---------------------------+
| Full-core design with   | deterministic     | speed; small statistical  |
| feedback and depletion  | (nodal diffusion) | noise would corrupt       |
|                         | with lattice-code | feedback                  |
|                         | cross sections    |                           |
+-------------------------+-------------------+---------------------------+
| Criticality safety,     | Monte Carlo       | exact geometry,           |
| benchmark analysis      |                   | continuous energy;        |
| (Godiva)                |                   | Chapter 7                 |
+-------------------------+-------------------+---------------------------+
| Small systems, voids,   | Monte Carlo or    | diffusion 5–11% low/high  |
| streaming, strong       | high-order        | in :math:`k` (Table 2.3), |
| absorbers               | transport — **not | Table 2.1                 |
|                         | diffusion**       |                           |
+-------------------------+-------------------+---------------------------+
| Localised sources in    | Monte Carlo (or   | ray effects (Pitfall 3 of |
| weakly scattering media | :math:`S_{N}`     | Ch. 2)                    |
|                         | with              |                           |
|                         | first-collision   |                           |
|                         | source)           |                           |
+-------------------------+-------------------+---------------------------+
| Deep penetration,       | **hybrid**        | analog FOM falls by       |
| detectors far behind    | (deterministic    | :math:`> 10^{3}` between  |
| shields                 | adjoint + Monte   | 2 and 10 mfp (Table 1.3)  |
|                         | Carlo)            |                           |
+-------------------------+-------------------+---------------------------+
| Whole-field quantities  | deterministic     | MC gives only what is     |
| (flux maps, adjoints,   |                   | tallied                   |
| perturbations)          |                   |                           |
+-------------------------+-------------------+---------------------------+
| Quantum ground states   | deterministic     | FD/Numerov reach          |
| (hydrogen: 1 dimension  |                   | :math:`10^{- 10}` in      |
| after separation)       |                   | milliseconds              |
+-------------------------+-------------------+---------------------------+
| Quantum many-body       | Monte Carlo (VMC, | the dimension             |
| ground states           | DMC)              | :math:`3N_{e}` makes      |
|                         |                   | grids impossible; error   |
|                         |                   | :math:`\propto N^{- 1/2}` |
|                         |                   | in any dimension          |
+-------------------------+-------------------+---------------------------+
| Resonance               | deterministic     | both exact methods agree  |
| self-shielding, many    | tables            | within 1.2σ, NR fails by  |
| temperatures and        | (Bondarenko,      | 10% at low dilution       |
| dilutions               | NR/WR) for        | (Table 4.1)               |
|                         | production; Monte |                           |
|                         | Carlo or          |                           |
|                         | fine-group        |                           |
|                         | slowing down for  |                           |
|                         | reference         |                           |
+-------------------------+-------------------+---------------------------+
| Within-group problems   | deterministic     | SI 9005 sweeps, GMRES     |
| with                    | with DSA or       | 414, DSA 10 (Table 5.2)   |
| :math:`c \rightarrow 1` | Krylov            |                           |
|                         | acceleration      |                           |
+-------------------------+-------------------+---------------------------+
| Large, loosely coupled  | either, but       | 585 → 28 outer iterations |
| cores (DR → 1)          | accelerated:      | (Table 5.1); MC local     |
|                         | Wielandt / CMFD   | error bars 7.8× too small |
|                         |                   | (Ch. 1)                   |
+-------------------------+-------------------+---------------------------+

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

Appendix A — Worked Solutions to the Exercises
==============================================

Chapter 1
---------

**1.1 Uniform point in a sphere; point on its surface.** The fraction of
volume inside radius :math:`r` is :math:`F(r) = r^{3}/R^{3}`. Setting
:math:`F(r) = \xi` gives :math:`r = R\xi^{1/3}`; the direction of the
position vector is isotropic, :math:`\mu = 2\xi_{2} - 1`,
:math:`\varphi = 2\pi\xi_{3}`. A point *on* the surface has
:math:`r = R` and the same isotropic :math:`(\mu,\varphi)`, because the
area element :math:`R^{2}\, d\mu\, d\varphi` is uniform in :math:`\mu`
and :math:`\varphi`. (Sampling :math:`\theta` uniformly instead of
:math:`\mu` would crowd points at the poles — a common error.)

**1.2 Collision versus absorption estimator.** The collision density is
:math:`\Sigma_{t}\phi` and the absorption density
:math:`\Sigma_{a}\phi`. The expectations are
:math:`\int\frac{\nu\Sigma_{f}}{\Sigma_{t}}\Sigma_{t}\phi\, dV = \int\nu\Sigma_{f}\phi\, dV`
and
:math:`\int\frac{\nu\Sigma_{f}}{\Sigma_{a}}\Sigma_{a}\phi\, dV = \int\nu\Sigma_{f}\phi\, dV`:
identical. In a highly scattering medium
(:math:`\Sigma_{a} \ll \Sigma_{t}`) the absorption estimator scores
rarely (once per history) with a large value
:math:`\nu\Sigma_{f}/\Sigma_{a}`, the collision estimator often with the
small value :math:`\nu\Sigma_{f}/\Sigma_{t}`; the collision estimator
has the smaller variance. The track-length estimator
:math:`\sum\nu\Sigma_{f}\ell` is usually best of all in optically thin
regions.

**1.3 Pure absorber.** The score is 1 with probability
:math:`p = e^{- T}` and 0 otherwise, so :math:`\sigma^{2} = p(1 - p)`
and the relative error of the mean is :math:`R = \sqrt{(1 - p)/(Np)}`.
For :math:`R = 0.01`, :math:`N = (1 - p)/\left( 10^{- 4}p \right)`:
:math:`T = 2`: :math:`6.4 \times 10^{4}`; :math:`T = 5`:
:math:`1.5 \times 10^{6}`; :math:`T = 10`: :math:`2.2 \times 10^{8}`
histories. The cost grows as :math:`e^{T}` — the deep-penetration
problem in its simplest form.

**1.4 Survival biasing and Russian roulette are unbiased.** At a
collision the analog game continues with weight 1 with probability
:math:`c`, expected outgoing weight :math:`c`; implicit capture
continues with weight :math:`c` with certainty — same expectation, so
every tally has the same mean. Russian roulette keeps a particle of
weight :math:`w < w_{low}` with probability :math:`w/w_{s}` and gives it
weight :math:`w_{s}`: expected weight
:math:`\left( w/w_{s} \right)w_{s} = w`. Both games preserve the
expected weight at every step, hence the expected score. For a pure
absorber :math:`c = 0`: implicit capture sets :math:`w = 0` at the first
collision, analog kills the particle — both score only uncollided
transmission, with the same variance and cost, so the FOM is unchanged.

**1.5 Local energy and its variance.** With
:math:`\psi = e^{- \alpha r}`,
:math:`\nabla^{2}\psi = \left( \alpha^{2} - 2\alpha/r \right)\psi`, so
:math:`H\psi/\psi = - \frac{1}{2}\left( \alpha^{2} - 2\alpha/r \right) - 1/r = - \alpha^{2}/2 + (\alpha - 1)/r`.
Under the density :math:`\propto r^{2}e^{- 2\alpha r}` (normalised:
:math:`4\alpha^{3}r^{2}e^{- 2\alpha r}`),
:math:`\langle r^{- 1}\rangle = \alpha` and
:math:`\langle r^{- 2}\rangle = 2\alpha^{2}`. Hence
:math:`E(\alpha) = - \alpha^{2}/2 + (\alpha - 1)\alpha = \alpha^{2}/2 - \alpha`
and
:math:`Var\left( E_{L} \right) = (\alpha - 1)^{2}\left( \langle r^{- 2}\rangle - \langle r^{- 1}\rangle^{2} \right) = \alpha^{2}(\alpha - 1)^{2}`.
Check against Table 1.2: :math:`\alpha = 0.9`: :math:`0.0081` (measured
0.0082); :math:`\alpha = 0.6`: 0.0576 (0.0523); :math:`\alpha = 1.4`:
0.314 (0.291). The measured values are slightly low for :math:`\alpha`
far from 1 because the :math:`1/r` score has a long tail that a finite
Metropolis run undersamples — Section 1.7, “heavy tails”.

**1.6 Gaussian trial function.** With :math:`\psi = e^{- \beta r^{2}}`:
:math:`\langle T\rangle = 3\beta/2` and
:math:`\langle V\rangle = - 2\sqrt{2\beta/\pi}`, so
:math:`E(\beta) = \frac{3\beta}{2} - 2\sqrt{\frac{2\beta}{\pi}}`.
Setting :math:`dE/d\beta = 0`: :math:`\beta^{*} = 8/(9\pi) = 0.28294`,
:math:`E^{*} = - 4/(3\pi) = - 0.42441` hartree, which lies
:math:`0.0756` hartree (15%) above the exact :math:`- 1/2` — the
variational bound is strict when the trial function has the wrong shape
(no cusp at :math:`r = 0`, wrong tail).
Var\ :math:`\left( E_{L} \right)` is non-zero for every :math:`\beta`.

**1.7 Dominance ratio.** For PUb,
:math:`D = 1/(3 \times 0.3264) = 1.0212` cm,
:math:`L^{2} = D/\Sigma_{a} = 10.09` cm\ :math:`^{2}`. With the Marshak
extrapolation :math:`a + \frac{2}{3}\lambda_{tr} = 62.04` cm,
:math:`B_{0} = \pi/(2 \times 62.04) = 0.02532` cm\ :math:`^{- 1}` and,
from Eq. (1.10),
:math:`DR = \left( 1 + L^{2}B_{0}^{2} \right)/\left( 1 + 9L^{2}B_{0}^{2} \right) = 0.951`.
Reducing a first-harmonic error by :math:`10^{- 3}` needs
:math:`g = \ln 10^{- 3}/\ln 0.951 \approx 138` generations, consistent
with the ≈ 100 generations the Shannon entropy needed to flatten in
Section 1.7 (the starting error was not purely first harmonic).

**1.8 Multiplicity generating function.**
:math:`G(z) = \sum_{\nu = 0}^{6}p_{\nu}z^{\nu}`, :math:`G(1) = 1`.
:math:`G'(1) = \sum\nu p_{\nu} = \bar{\nu}`;
:math:`G''(1) = \sum\nu(\nu - 1)p_{\nu} = \overline{\nu(\nu - 1)}`.
Diven factor :math:`D = G''(1)/\left\lbrack G'(1) \right\rbrack^{2}`.
Variance of :math:`\nu`: :math:`G''(1) + G'(1) - G'(1)^{2}`.

Chapter 2
---------

**2.1** :math:`P_{1}` **equations and Marshak.** For :math:`N = 1`, Eq.
(2.3) with :math:`l = 0`: :math:`J' + \Sigma_{a}\phi = Q`; with
:math:`l = 1`: :math:`\frac{1}{3}\phi' + \Sigma_{t}J = 0`,
i.e. :math:`J = - D\phi'`. With
:math:`\psi = \frac{1}{2}(\phi + 3\mu J)`, the partial current entering
through the right face is
:math:`J^{-} = \int_{- 1}^{0}|\mu|\psi\, d\mu = \frac{\phi}{4} - \frac{J}{2}`.
Setting :math:`J^{-} = 0` gives :math:`J = \phi/2`,
i.e. :math:`- D\phi' = \phi/2`, the Marshak condition
:math:`\phi/2 + D\phi' = 0` used in diff1d and in the DSA solver.

**2.2 From the generating function.** At :math:`\mu = 1`:
:math:`\left( 1 - 2t + t^{2} \right)^{- 1/2} = (1 - t)^{- 1} = \sum t^{l}`,
so :math:`P_{l}(1) = 1`. Replacing :math:`\mu \rightarrow - \mu`,
:math:`t \rightarrow - t` leaves the left side unchanged, so
:math:`P_{l}( - \mu)( - t)^{l} = P_{l}(\mu)t^{l}`,
i.e. :math:`P_{l}( - \mu) = ( - 1)^{l}P_{l}(\mu)`. Differentiating
:math:`g = \left( 1 - 2\mu t + t^{2} \right)^{- 1/2}` in :math:`t`:
:math:`\left( 1 - 2\mu t + t^{2} \right)\,\partial_{t}g = (\mu - t)g`.
Inserting the series and equating the coefficients of :math:`t^{l}`
gives
:math:`(l + 1)P_{l + 1} - 2\mu lP_{l} + (l - 1)P_{l - 1} = \mu P_{l} - P_{l - 1}`,
i.e. Eq. (2.2).

**2.3 Gauss exactness.** Let :math:`p` have degree :math:`\leq 2N - 1`.
Divide by :math:`P_{N}`: :math:`p = qP_{N} + r` with
:math:`\deg q,\deg r \leq N - 1`. Then
:math:`\int_{- 1}^{1}p = \int qP_{N} + \int r = \int r` by orthogonality
of :math:`P_{N}` to all lower-degree polynomials, and
:math:`\sum w_{n}p\left( \mu_{n} \right) = \sum w_{n}r\left( \mu_{n} \right)`
because :math:`P_{N}\left( \mu_{n} \right) = 0`; the :math:`N`-point
interpolatory rule integrates the degree-:math:`(N - 1)` polynomial
:math:`r` exactly. A double-Gauss rule applies an :math:`N/2`-point
Gauss rule on each half-range; if :math:`\psi` is a polynomial of degree
:math:`\leq N - 2` on :math:`\lbrack 0,1\rbrack` then :math:`\mu\psi`
has degree :math:`\leq N - 1 \leq 2(N/2) - 1` and the half-range moment
is exact, *even though* :math:`\psi` jumps at :math:`\mu = 0`.

**2.4 Diamond-difference transmission.** With :math:`q = 0`, Eq. (2.8)
gives
:math:`\psi_{c} = \frac{2\mu/\Delta}{\Sigma_{t} + 2\mu/\Delta}\psi_{in}`
and
:math:`\psi_{out} = 2\psi_{c} - \psi_{in} = \frac{1 - \tau/2\mu}{1 + \tau/2\mu}\psi_{in}`.
The [1/1] Padé approximant of :math:`e^{- x}` is
:math:`(1 - x/2)/(1 + x/2)`: identical with :math:`x = \tau/\mu`. It is
second-order accurate for small :math:`x`, but negative for
:math:`x > 2`. The step-characteristic scheme uses the exact solution
for a flat source,
:math:`\psi_{out} = \psi_{in}e^{- x} + \frac{q}{\Sigma_{t}}\left( 1 - e^{- x} \right)`:
always positive, first-order accurate in thin cells.

**2.5 Fourier analysis.** Insert
:math:`\phi^{\ell} = \omega^{\ell}e^{i\lambda\Sigma_{t}x}` into an
infinite-medium sweep:
:math:`\psi = \frac{c\Sigma_{t}\phi/2}{\Sigma_{t}(1 + i\lambda\mu)}`,
and
:math:`\int_{- 1}^{1}\psi\, d\mu = c\phi\int_{0}^{1}\frac{d\mu}{1 + \lambda^{2}\mu^{2}} = c\frac{\arctan\lambda}{\lambda}\phi`:
Eq. (2.9). With :math:`\Sigma_{t} = 1` and
:math:`A = \arctan\lambda/\lambda`, the sweep gives
:math:`\phi^{\ell + 1/2} = cA\,\phi^{\ell}`. The DSA correction solves
:math:`\left( \lambda^{2}/3 + 1 - c \right)f = c\left( \phi^{\ell + 1/2} - \phi^{\ell} \right) = c(cA - 1)\phi^{\ell}`
(diffusion operator with :math:`D = 1/3`, :math:`\Sigma_{a} = 1 - c`,
applied to the Fourier mode). Hence
:math:`\phi^{\ell + 1} = \phi^{\ell + 1/2} + f = \left\lbrack cA - c(1 - cA)/\left( \lambda^{2}/3 + 1 - c \right) \right\rbrack\phi^{\ell}`,
Eq. (2.10) [8, Sec. 2]. For :math:`c = 1` it becomes
:math:`A - 3(1 - A)/\lambda^{2}`, whose modulus is largest at
:math:`\lambda^{*} \approx 2.53` with value 0.22467: the
worst-converging mode is a wavelength of about
:math:`2\pi/2.53 \approx 2.5` mean free paths — neither flat (handled by
diffusion) nor rapidly varying (damped by transport).

**2.6 Case eigenvalue for** :math:`c = 0.8`\ **.** Solving
:math:`1 = 0.8\,\nu_{0}\tanh^{- 1}\left( 1/\nu_{0} \right)` gives
:math:`\nu_{0} = 1.40763`, :math:`1/\nu_{0} = 0.71041`
(mfp\ :math:`^{- 1}`), against the diffusion value
:math:`\sqrt{3(1 - c)} = 0.77460`: diffusion over-estimates the decay
rate by 9%. For :math:`c \rightarrow 1`,
:math:`\nu_{0} \rightarrow \infty` and the expansion
:math:`\tanh^{- 1}\left( 1/\nu_{0} \right) = 1/\nu_{0} + 1/\left( 3\nu_{0}^{3} \right) + \ldots`
gives :math:`1 - c \approx c/\left( 3\nu_{0}^{2} \right)`,
i.e. :math:`1/\nu_{0} \approx \sqrt{3(1 - c)}`: the two agree because
long-wavelength transport solutions are diffusive.

**2.7 Diffusion critical half-thickness of Ua.** :math:`D = 1.0212` cm,
:math:`B^{2} = \left( \nu\Sigma_{f} - \Sigma_{a} \right)/D`,
:math:`B = 0.30965` cm\ :math:`^{- 1}`. (a) Marshak:
:math:`\tan(Ba) = 1/(2DB)` gives :math:`a = 3.2516` cm, **13% larger**
than the exact 2.872934 cm. (b) Extrapolation distance:
:math:`a = \pi/(2B) - 0.7104\lambda_{tr} = 2.8963` cm, only **0.8%
larger**. The transport-corrected extrapolation length [3, Eq. 5-14]
removes most of the boundary error; the Marshak condition (natural for
:math:`P_{1}`, used in our code) is cruder — this explains much of the
9% :math:`k` error of Table 2.3.

**2.8 Spherical** :math:`S_{N}`\ **.**
:math:`\frac{\mu}{r^{2}}\partial_{r}\left( r^{2}\psi \right) + \frac{1}{r}\partial_{\mu}\left\lbrack \left( 1 - \mu^{2} \right)\psi \right\rbrack + \Sigma_{t}\psi = q`
(conservative form) [1, Sec. 4-4]. The :math:`\mu`-derivative is
differenced with angular-redistribution coefficients
:math:`\alpha_{n \pm 1/2}` fixed by requiring that a flat flux be
preserved; the sweep in angle starts at :math:`\mu = - 1`, where the
redistribution term vanishes. The starting direction is solved as a
slab-like equation, then the angular diamond relation
:math:`\psi_{n} = \frac{1}{2}\left( \psi_{n - 1/2} + \psi_{n + 1/2} \right)`
advances to the next ordinate. At :math:`r = 0` the inward-moving flux
is reflected.

Chapter 3
---------

**3.1 Homogeneous solution and stability of the** :math:`E_{n}`
**recurrence.** The homogeneous recurrence
:math:`y_{n + 1} = - \frac{x}{n}y_{n}` has the solution
:math:`y_{n} = \frac{( - x)^{n - 1}}{(n - 1)!}y_{1}`,
i.e. :math:`\propto ( - x)^{n}/n!`. An error committed at step :math:`m`
evolves as this homogeneous solution, so in forward recurrence it is
multiplied by :math:`\prod_{j = m}^{n - 1}(x/j)`: once :math:`n > x`
every factor is below one and the error decays faster than
:math:`E_{n}(x)` itself (which falls only like :math:`e^{- x}/(x + n)`).
Hence :math:`E_{n}` is the *dominant* solution in the forward direction,
and forward recurrence is stable; backward the multipliers :math:`j/x`
exceed one for :math:`j > x` and the error grows — exactly what the
figure of Section 3.6 shows.

**3.2 Cost of skip-ahead.** Writing :math:`k = \sum_{j}^{}k_{j}2^{j}`
with :math:`\lfloor\log_{2}k\rfloor + 1` bits, square-and-multiply
performs one squaring per bit and one extra multiplication per non-zero
bit: at most :math:`2\lceil\log_{2}k\rceil` products. For
:math:`k = 10^{12}` (40 bits, 13 of them non-zero): 40 squarings + 13
multiplications + 1 final product with :math:`x_{n}` = 54 modular
products, against :math:`10^{12}` for stepping.

**3.3 Collision orders needed for** :math:`10^{- 6}`\ **.** With
:math:`T_{n} \approx T_{10}\rho^{\, n - 10}`, :math:`T_{10} = 0.003362`,
:math:`\rho = 0.704717`, the tail after :math:`N` is
:math:`T_{N}\rho/(1 - \rho)`. Requiring it below :math:`10^{- 6}` gives
:math:`N \geq 10 + \ln\left\lbrack 10^{- 6}(1 - \rho)/\left( \rho T_{10} \right) \right\rbrack/\ln\rho \approx 35.7`,
i.e. **36 collision orders**.

**3.4 Infinite-medium Neumann series.** A unit isotropic source gives
uncollided collision density 1 (per cm³ per source neutron, all neutrons
collide eventually); each collision re-emits a fraction :math:`c`, so
the :math:`n`-th collision density is :math:`c^{n}`. The total collision
density is :math:`\sum c^{n} = 1/(1 - c)` and :math:`\phi =` collision
density\ :math:`/\Sigma_{t} = \frac{1}{\Sigma_{t}(1 - c)} = \frac{1}{\Sigma_{a}}`.
The series converges because :math:`\rho = c < 1`, the infinite-medium
spectral radius of source iteration.

**3.5 Sturm sequence.** Gaussian elimination without pivoting on the
tridiagonal :math:`\mathbf{H} - \lambda\mathbf{I}` produces pivots
:math:`q_{1} = d_{1} - \lambda`,
:math:`q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}`. Then
:math:`\mathbf{H} - \lambda\mathbf{I} = \mathbf{LD}\mathbf{L}^{T}` with
:math:`\mathbf{D} = diag\left( q_{i} \right)`. By Sylvester’s law of
inertia :math:`\mathbf{H} - \lambda\mathbf{I}` and :math:`\mathbf{D}`
have the same number of negative eigenvalues, so the number of negative
pivots equals the number of eigenvalues of :math:`\mathbf{H}` below
:math:`\lambda` — the counting function used for bisection in
fd_hydrogen.f90.

Chapter 4
---------

**4.1 Asymptotic flux.** For hydrogen (:math:`\alpha = 0`) without
absorption, Eq. (4.1) reads
:math:`F(E) = \int_{E}^{\infty}F(E')\, dE'/E'` for :math:`E` well below
the source. Trying :math:`F = S_{0}/E`:
:math:`\int_{E}^{\infty}S_{0}E'^{- 2}dE' = S_{0}/E`. ✓. With
:math:`u = \ln\left( E_{s}/E \right)`,
:math:`\phi(u) = E\phi(E) = F(E)E/\Sigma_{t} = S_{0}/\Sigma_{t}`:
constant per unit lethargy.

**4.2 Area conservation and** :math:`I_{\infty}`\ **.**
:math:`\int\psi\, dx = \frac{\xi}{2\sqrt{\pi}}\int\int\frac{e^{- \xi^{2}(x - y)^{2}/4}}{1 + y^{2}}dy\, dx = \int\frac{dy}{1 + y^{2}} \cdot \frac{\xi}{2\sqrt{\pi}}\int e^{- \xi^{2}s^{2}/4}ds = \pi \cdot 1`,
independent of :math:`\xi` (Fubini). Hence
:math:`I_{\infty} = \int\sigma_{\gamma}\frac{dE}{E} \approx \frac{\sigma_{0}\Gamma_{\gamma}}{\Gamma E_{0}}\int\psi\, dE = \frac{\sigma_{0}\Gamma_{\gamma}}{\Gamma E_{0}}\frac{\Gamma}{2}\pi = \frac{\pi\sigma_{0}\Gamma_{\gamma}}{2E_{0}} = 128.5`
b, against 128.34 b computed over 4–50 eV (the 0.1% difference is the
part of the Lorentzian tail outside the window and the
:math:`\sqrt{E_{0}/E}` factor).

**4.3 Practical width.**
:math:`\Gamma_{p} = \Gamma\sqrt{\sigma_{0}/\sigma_{b}}`: for
:math:`\sigma_{b} = 20.6` b, :math:`\Gamma_{p} = 0.83` eV; for
:math:`\sigma_{b} = 1010.6` b, :math:`\Gamma_{p} = 0.119` eV. The energy
lost in a collision with U-238 is up to
:math:`\left( 1 - \alpha_{U} \right)E_{0} = 0.111` eV, with hydrogen up
to :math:`E_{0} = 6.7` eV. At low dilution :math:`\Gamma_{p} \gg 0.111`
eV: the absorber is “infinitely heavy” on the scale of the resonance —
**WR**. At :math:`\sigma_{d} = 1000` b, :math:`\Gamma_{p} \approx 0.12`
eV is comparable with the U-238 energy loss: neither limit is exact, and
indeed NR and WR bracket the reference in Table 4.1 (0.96865 and 0.96774
against 0.96787). For both, hydrogen scattering is “narrow”
(:math:`\Gamma_{p} \ll 6.7` eV).

**4.4 Why MC and the deterministic solution must agree.** Both solve Eq.
(4.1) exactly for the same cross-section table — Monte Carlo by
sampling, the recurrence (4.7) by quadrature converged to
:math:`10^{- 6}`; NR and WR change the equation. To resolve a difference
of 0.0002 at :math:`3\sigma` with :math:`p = 0.779`:
:math:`\sigma = 6.7 \times 10^{- 5} = \sqrt{p(1 - p)/N}`, so
:math:`N \approx 3.9 \times 10^{7}` histories.

**4.5 Doppler coefficient.**
:math:`\frac{1}{p}\frac{\Delta p}{\Delta T} = \frac{0.90676 - 0.91537}{0.91537 \times 700\ K} = - 1.34 \times 10^{- 5}`
K\ :math:`^{- 1}` at :math:`\sigma_{d} = 100` b: negative, as required
for a stable reactor; real fuel adds hundreds of resonances, giving the
familiar few pcm/K.

Chapter 5
---------

**5.1 Wielandt dominance ratio.** :math:`1/k_{0} = 0.445817`,
:math:`1/k_{1} = 1/\left( 0.976k_{0} \right) = 0.456780`,
:math:`1/k_{e} = 1/\left( k_{0} + 0.05 \right) = 0.436097`:
:math:`{DR}_{W} = (0.445817 - 0.436097)/(0.456780 - 0.436097) = 0.470`.
A factor :math:`10^{- 10}` needs
:math:`\ln 10^{- 10}/\ln 0.470 \approx 30` iterations — Table 5.1 shows
28 (the shift tightens as :math:`k^{(n)}` converges). Plain power
iteration: :math:`\ln 10^{- 10}/\ln 0.976 \approx 948`, against 585
measured, because the stopping test is on :math:`|\Delta k|`, and
:math:`k` — a ratio of integrals — converges faster than the source
shape (Section 1.1.4), so the test is met before the source error has
fallen by :math:`10^{- 10}`.

**5.2 GMRES properties.** With :math:`m = 1`,
:math:`\phi_{1} = \phi_{0} + y\, r_{0}` and the residual
:math:`r_{0} - yAr_{0}` is minimised over :math:`y`: the least-squares
solution of a one-dimensional problem. In general GMRES minimises over
:math:`\mathcal{K}_{m}`, i.e. over all polynomials :math:`p_{m}` with
:math:`p_{m}(0) = 1`:
:math:`\parallel r_{m} \parallel = \min \parallel p_{m}(A)r_{0} \parallel`.
If :math:`A = I - K` is diagonalisable with :math:`d` distinct
eigenvalues :math:`\lambda_{i}`, the polynomial
:math:`p(z) = \prod_{i}^{}\left( 1 - z/\lambda_{i} \right)` of degree
:math:`d` annihilates :math:`r_{0}`, so (in exact arithmetic) GMRES
terminates in at most :math:`d` iterations.

**5.3 AR(1) autocorrelation time.** :math:`\rho(t) = \lambda^{t}`, so
:math:`\tau_{int} = \frac{1}{2} + \sum_{t \geq 1}^{}\lambda^{t} = \frac{1}{2} + \frac{\lambda}{1 - \lambda} = \frac{1 + \lambda}{2(1 - \lambda)}`.
Blocks of length :math:`B \gg \tau_{int}` are nearly independent, and
the blocked variance of the mean tends to :math:`2\tau_{int}Var/N`: the
plateau height relative to the naive error is
:math:`\sqrt{2\tau_{int}}`. At :math:`\delta = 1`,
:math:`\sqrt{2 \times 10.2} = 4.5`, matching
:math:`1.30 \times 10^{- 3}/2.9 \times 10^{- 4}`.

**5.4 DSA iteration count independent of** :math:`c`\ **.** By Eq.
(2.10) :math:`\rho_{DSA} \leq 0.2247c < 0.23` for all :math:`c \leq 1`,
so the error falls by at least a factor 4.4 per iteration;
:math:`10^{- 8}` needs at most :math:`\ln 10^{- 8}/\ln 0.23 \approx 13`
iterations whatever :math:`c` — 10 measured, because the finite slab
damps the worst Fourier modes.

Chapter 6
---------

**6.1 Truncation errors.** With :math:`r = \tau/\mu`:
:math:`e^{- r} = 1 - r + \frac{r^{2}}{2} - \frac{r^{3}}{6} + \ldots`;
the step scheme :math:`\frac{1}{1 + r} = 1 - r + r^{2} - r^{3} + \ldots`
differs by :math:`\frac{r^{2}}{2}`; diamond
:math:`\frac{1 - r/2}{1 + r/2} = 1 - r + \frac{r^{2}}{2} - \frac{r^{3}}{4} + \ldots`
differs by :math:`\frac{r^{3}}{12}`. Over :math:`T/\tau` cells the local
errors accumulate to :math:`O(r)` and :math:`O\left( r^{2} \right)`:
global orders 1 and 2 (stability lets the errors add rather than
multiply).

**6.2 Bernoulli diagnostics.** With score 1 with probability :math:`p`:
:math:`R^{2} = \frac{1 - p}{Np} \approx \frac{1}{Np}` and
:math:`VOV \approx \frac{1}{Np}`. For :math:`p = e^{- 10}`,
:math:`N = 2000`: :math:`Np = 0.091`, :math:`R \approx 3.3`,
:math:`VOV \approx 11` — the *expected* values. In Table 6.2 the means
are taken over replicas that actually scored (mostly exactly one score),
for which :math:`R \approx 1` and :math:`VOV \approx 1`: the diagnostics
are themselves biased when the event is that rare, but both are still
ten times the acceptance limit of 0.1.

**6.3 GCI for diffusion.** With 80, 160, 320 cells:
:math:`k = 0.90723218`, :math:`0.90722400`, :math:`0.90722196`;
:math:`p = 2.000`,
:math:`GCI = 1.25 \times \left| k_{320} - k_{160} \right|/k_{320}/\left( 2^{2} - 1 \right) = 9.4 \times 10^{- 7}`,
i.e. a band of :math:`\pm 8.5 \times 10^{- 7}` in :math:`k`. The exact
diffusion eigenvalue 0.90722127 differs from :math:`k_{320}` by
:math:`6.8 \times 10^{- 7}`: inside the band. (The transport value 1.0
is of course far outside: GCI measures discretisation error only.)

**6.4 Sampling error of a coverage frequency.** A frequency estimated
from 1000 independent replicas with true value 0.683 has standard
deviation :math:`\sqrt{0.683 \times 0.317/1000} = 0.0147`; the observed
0.660–0.690 lie within :math:`1.6\sigma` of 0.683. Coverage of 0.096 is
:math:`40\sigma` away: a genuine failure.

Chapter 7
---------

**7.1 Code comparison table.** The table has 15 rows :math:`(R,\theta)`
and columns: MCNP F4 (He-3 rate), MCNP F25 (point flux), OpenMC (cell
flux and (n,p)), Geant4 (track-length flux), MAVRIC (point detector).
Discrepancies above :math:`3\sigma` are expected from (i) different
libraries or missing :math:`S(\alpha,\beta)` (thermal response), (ii)
point versus volume detectors near the block (25 cm detectors are only
5–10 cm from the surface), (iii) the Geant4 reaction count, which
includes all ``neutronInelastic`` channels of He-3 (to be checked
against the (n,p) channel only), (iv) MAVRIC’s multigroup data
(v7-200n47g) against continuous energy.

**7.2 Count rate.** Count rate :math:`= S \times m \times R_{np}`, where
:math:`S` is the specific neutron emission rate of Cf-252 (about
:math:`2.3 \times 10^{6}` s\ :math:`^{- 1}`\ µg\ :math:`^{- 1}`
[VERIFY]), :math:`m = 10` µg, and :math:`R_{np}` the computed reactions
per source neutron in one detector. For 1% statistics, :math:`10^{4}`
counts are needed, i.e. :math:`t = 10^{4}/\left( SmR_{np} \right)`; for
an *assumed* :math:`R_{np} = 10^{- 6}` (replace it by the computed
value) this is
:math:`10^{4}/\left( 2.3 \times 10^{6} \times 10 \times 10^{- 6} \right) \approx 435`
s, about 7 minutes.

**7.3 Symmetry.** In Problem B the geometry (a sphere at the origin) and
the source are invariant under rotation, so the flux depends only on
:math:`R`; a statistically significant angular variation means a
geometry, source-sampling or tally error. Problem A has no rotational
symmetry: the lead slab and the cube corners make the flux depend on
:math:`\theta`.

**7.4** :math:`k_{1}` **versus** :math:`k_{eff}`\ **.** Expanding the
uniform Watt source in eigenfunctions, Eq. (1.5), the first generation
produces :math:`k_{0}a_{0}S_{0} + \sum k_{n}a_{n}S_{n}` fission
neutrons; the ratio to the source is a weighted mean of
:math:`k_{0},k_{1},\ldots`, not :math:`k_{0}`. Iterating — storing the
fission sites of generation :math:`g` as the source of :math:`g + 1`
(e.g. by writing them to a file at ``EndOfEventAction`` and reading them
in ``GeneratePrimaries``), with renormalisation and inactive generations
— reproduces the power iteration of Chapter 1 and converges to
:math:`k_{eff}`.

**7.5 AmBe source in OpenMC.** Replace ``stats.Watt`` by
``stats.Tabular(energies_eV, probabilities, interpolation='histogram')``
from an evaluated AmBe spectrum (ISO 8529); keep ``stats.Point`` and
``stats.Isotropic``; renormalise the per-source results with the AmBe
emission rate; note that AmBe also emits 4.4 MeV gamma rays (enable
photon transport if the detector is gamma-sensitive) and that the source
capsule (steel) should be modelled.

Appendix B — The Numerov Method for the Hydrogen Atom
=====================================================

**Scheme.** For :math:`u'' = f(r)u` with
:math:`f = l(l + 1)/r^{2} - 2/r - 2E`, Taylor expansion of
:math:`u_{i \pm 1}` and elimination of :math:`u^{(4)}` through
:math:`u^{(4)} = (fu)''` gives the Numerov recurrence, local error
:math:`O\left( h^{6} \right)`, global error
:math:`O\left( h^{4} \right)` [2, Ch. 8 context; standard]:

.. math:: u_{i + 1}\left( 1 - \frac{h^{2}f_{i + 1}}{12} \right) = 2u_{i}\left( 1 + \frac{5h^{2}f_{i}}{12} \right) - u_{i - 1}\left( 1 - \frac{h^{2}f_{i - 1}}{12} \right).\quad\quad(B.1)

**Shooting.** Integrate outward from :math:`r = 0` for trial :math:`E`;
the :math:`n`-th state with angular momentum :math:`l` has
:math:`n - l - 1` interior nodes. Bisection on the node count brackets
:math:`E_{n}`; the number of sign changes of :math:`u` on
:math:`\left\lbrack 0,R_{\max} \right\rbrack` jumps by one each time
:math:`E` crosses an eigenvalue (Sturm oscillation theorem).

**The Coulomb singularity — a pitfall.** For :math:`l = 0`,
:math:`f(r) \sim - 2/r`, so :math:`f_{0}` is infinite, but
:math:`f(r)u(r) \rightarrow - 2` because :math:`u \sim r`. A naive start
(:math:`u_{0} = 0`, :math:`u_{1} = h`, drop the :math:`f_{0}u_{0}` term)
commits an :math:`O\left( h^{2} \right)` error in the first step that
pollutes the whole solution. The correct start uses the series
:math:`u = r^{l + 1}\left( 1 - r/(l + 1) + \ldots \right)` and keeps the
finite limit of :math:`f_{0}u_{0}`:

::

   u1 = h**(l + 1) * (1.0 - h / (l + 1))     # series start
   g0 = -2.0 if l == 0 else 0.0               # lim_{r->0} f(r) u(r)
   u2 = (2*u1*(1 + 5*h*h*f1/12) + h*h*g0/12) / (1 - h*h*f2/12)

**Verification and observed order.** :math:`E_{1}` for
:math:`R_{\max} = 60`:

+-----------+-----------------------------+-----------------------------+-----------------------------+-----------------------------+------------------------------+
| :math:`h` | **0.08**                    | **0.04**                    | **0.02**                    | **0.01**                    | **0.005**                    |
+===========+=============================+=============================+=============================+=============================+==============================+
| naive     | :math:`2.0 \times 10^{- 3}` | :math:`5.1 \times 10^{- 4}` | :math:`1.3 \times 10^{- 4}` | :math:`3.3 \times 10^{- 5}` | :math:`8.3 \times 10^{- 6}`  |
| start:    |                             |                             |                             |                             |                              |
| error     |                             |                             |                             |                             |                              |
+-----------+-----------------------------+-----------------------------+-----------------------------+-----------------------------+------------------------------+
| series    | :math:`7.2 \times 10^{- 6}` | :math:`4.5 \times 10^{- 7}` | :math:`2.8 \times 10^{- 8}` | :math:`1.8 \times 10^{- 9}` | :math:`1.1 \times 10^{- 10}` |
| start:    |                             |                             |                             |                             |                              |
| error     |                             |                             |                             |                             |                              |
+-----------+-----------------------------+-----------------------------+-----------------------------+-----------------------------+------------------------------+

Observed orders: **1.97** (naive) and **3.997** (series) against the
theoretical 4. The Python and Fortran codes (numerov_h.py,
numerov_h.f90) give identical eigenvalues to 10 digits; at
:math:`h = 0.01` the series start is 20 000 times more accurate than the
naive start at the same cost.

.. figure:: media/rId245.png
   :width: 3.61667in

   Numerov for hydrogen: the singular start degrades a fourth-order    method to second order.

Appendix C — Program Listings
=============================

All programs are distributed in the accompanying archive
``lecture_codes.zip`` with the same directory layout. Python 3 (NumPy,
SciPy and Matplotlib for the study scripts only); Fortran 90 compiled
with ``gfortran -O2`` (Monte Carlo codes additionally
``-ffp-contract=off``).

C.1 Monte Carlo (Chapter 1)
---------------------------

**Listing —** ``mc/rng.py``

::

   """rng.py -- portable 48-bit multiplicative congruential generator.

   x_{n+1} = g * x_n  mod 2^48,   g = 5^19   (the classic MCNP4 generator).
   xi_n    = x_n / 2^48  in (0,1).

   The multiplication is split into 24-bit halves so that the *same* integer
   arithmetic can be written in Fortran 90 with 64-bit integers without
   overflow.  Python and Fortran therefore produce bit-identical streams,
   which lets us cross-check the two implementations history by history.
   """
   G = 5**19
   G_HI, G_LO = G >> 24, G & 0xFFFFFF
   M24 = 1 << 24
   M48 = 1 << 48


   class LCG48:
       def __init__(self, seed=19073486328125):
           self.x = seed % M48
           if self.x % 2 == 0:          # multiplicative LCG needs an odd seed
               self.x += 1

       def next(self):
           x = self.x
           x_hi, x_lo = x >> 24, x & 0xFFFFFF
           # (x*g) mod 2^48 using only products < 2^48  (mirrors the Fortran code)
           mid = (x_hi * G_LO + x_lo * G_HI) % M24
           self.x = (x_lo * G_LO + mid * M24) % M48
           return self.x / M48


   class BadLCG:
       """Kalos & Whitlock (2008) Eq. 9.22: lambda = 2^18+1, P = 2^35, b = 1."""
       def __init__(self, seed=314159265):
           self.x = seed

       def next(self):
           self.x = ((2**18 + 1) * self.x + 1) % (2**35)
           return self.x / 2**35

**Listing —** ``mc/rng_mod.f90``

::

   ! rng_mod.f90 -- portable 48-bit multiplicative congruential generator
   !   x_{n+1} = g*x_n mod 2^48 , g = 5^19 ; xi = x/2^48
   ! Integer products are split into 24-bit halves so every intermediate
   ! value is < 2^48 and fits a 64-bit signed integer: bit-identical to rng.py.
   module rng_mod
     implicit none
     integer, parameter :: i8 = selected_int_kind(18)
     integer, parameter :: dp = kind(1.0d0)
     integer(i8), parameter :: G    = 19073486328125_i8        ! 5**19
     integer(i8), parameter :: M24  = 16777216_i8              ! 2**24
     integer(i8), parameter :: M48  = 281474976710656_i8       ! 2**48
     integer(i8), parameter :: G_HI = G / M24, G_LO = mod(G, M24)
     integer(i8), save :: state = 19073486328125_i8
   contains
     subroutine rng_seed(s)
       integer(i8), intent(in) :: s
       state = mod(s, M48)
       if (mod(state, 2_i8) == 0) state = state + 1
     end subroutine rng_seed

     function rng() result(xi)
       real(dp) :: xi
       integer(i8) :: x_hi, x_lo, mid
       x_hi = state / M24
       x_lo = mod(state, M24)
       mid   = mod(x_hi*G_LO + x_lo*G_HI, M24)
       state = mod(x_lo*G_LO + mid*M24, M48)
       xi = real(state, dp) / real(M48, dp)
     end function rng
   end module rng_mod

**Listing —** ``mc/mc_keff.py``

::

   #!/usr/bin/env python3
   """mc_keff.py -- analog one-group Monte Carlo k-eigenvalue (power iteration).

   Geometry : bare slab  -a < x < a   (geom='slab')
              bare sphere r < R       (geom='sphere')
   Physics  : one energy group, isotropic scattering, nu neutrons per fission.
   Estimator: collision estimator  k = (1/N) * sum_collisions nu*Sig_f/Sig_t .

   Algorithm (Lewis & Miller 1984, Sec. 7-8; Kalos & Whitlock 2008, Ch. 6):
     1. N source sites (generation 0) sampled uniformly in the body.
     2. Each neutron is tracked: free flight s = -ln(xi)/Sig_t, test leakage,
        collide: scatter / fission / capture chosen with one random number.
     3. Fission sites (int(nu/k + xi) per fission) form the next generation.
     4. Bank is renormalised to N by sampling with replacement.
     5. Skip n_inactive generations (source convergence), average the rest.

   The random-number consumption order is identical to mc_keff.f90, so the
   two programs reproduce each other's tallies.

   usage: python3 mc_keff.py slab 2.256751 PUb 2000 50 250
          (geom, size[cm], material PUa|PUb|Ua|Ub, N per generation, inactive, active)
   """
   import math
   import sys
   from rng import LCG48

   MATERIALS = {   # Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)
       'PUa': dict(nu=3.24, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
       'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
       'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
       'Ub':  dict(nu=2.797101, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
   }


   GEN_FLUX = []      # per-generation flux tallies (for correlation studies)


   def run(geom, size, mat, N, n_inact, n_act, nbins=20, seed=1234567,
           start='uniform', verbose=False):
       m_ = MATERIALS[mat]
       nu, SIG_T, SIG_F, SIG_S = m_['nu'], m_['st'], m_['sf'], m_['ss']
       GEN_FLUX.clear()
       r = LCG48(seed)
       p_s = SIG_S / SIG_T
       p_f = (SIG_S + SIG_F) / SIG_T
       k_coll_per = nu * SIG_F / SIG_T
       a = size

       def iso_dir():
           mu = 2.0 * r.next() - 1.0
           if geom == 'slab':
               return (mu,)
           phi = 2.0 * math.pi * r.next()
           st = math.sqrt(max(0.0, 1.0 - mu * mu))
           return (st * math.cos(phi), st * math.sin(phi), mu)

       def bin_of(p):
           if geom == 'slab':
               return min(nbins - 1, int((p[0] + a) / (2 * a) * nbins))
           rr = math.sqrt(p[0]**2 + p[1]**2 + p[2]**2)
           return min(nbins - 1, int(rr / a * nbins))

       # ---- initial source -------------------------------------------------
       bank = []
       for _ in range(N):
           if geom == 'slab':
               x = a * (2.0 * r.next() - 1.0) if start == 'uniform' else 0.98 * a
               bank.append((x,))
           else:
               rr = a * r.next() ** (1.0 / 3.0)
               u = iso_dir()
               bank.append((rr * u[0], rr * u[1], rr * u[2]))

       k_prev = 1.0
       ks, Hs = [], []
       flux = [0.0] * nbins
       for gen in range(n_inact + n_act):
           new_bank = []
           k_sum = 0.0
           gflux = [0.0] * nbins
           for site in bank:
               p = list(site)
               u = iso_dir()
               while True:
                   s = -math.log(r.next()) / SIG_T
                   if geom == 'slab':
                       db = (a - p[0]) / u[0] if u[0] > 0 else (
                           (-a - p[0]) / u[0] if u[0] < 0 else 1e30)
                   else:
                       b = p[0]*u[0] + p[1]*u[1] + p[2]*u[2]
                       c = p[0]**2 + p[1]**2 + p[2]**2 - a * a
                       db = -b + math.sqrt(max(0.0, b * b - c))
                   if s >= db:
                       break                                   # leakage
                   for i in range(len(p)):
                       p[i] += s * u[i]
                   k_sum += k_coll_per                         # collision estimator
                   if gen >= n_inact:
                       b_ = bin_of(p)
                       flux[b_] += 1.0 / SIG_T                 # collision flux tally
                       gflux[b_] += 1.0 / SIG_T
                   xi = r.next()
                   if xi < p_s:                                # scatter
                       u = iso_dir()
                   elif xi < p_f:                              # fission
                       nn = int(nu / k_prev + r.next())
                       for _ in range(nn):
                           new_bank.append(tuple(p))
                       break
                   else:                                       # capture
                       break
           k_gen = k_sum / N
           if gen >= n_inact:
               GEN_FLUX.append([g_ / N for g_ in gflux])
           # Shannon entropy of the source (diagnostic of source convergence)
           cnt = [0] * nbins
           for st in bank:
               cnt[bin_of(st)] += 1
           H = -sum((c_ / N) * math.log2(c_ / N) for c_ in cnt if c_ > 0)
           ks.append(k_gen)
           Hs.append(H)
           if verbose:
               print(f"gen {gen:4d}  k = {k_gen:.6f}  H = {H:.4f}  bank = {len(new_bank)}")
           k_prev = k_gen
           # renormalise the bank to N sites
           M = len(new_bank)
           bank = [new_bank[int(r.next() * M)] for _ in range(N)]
       act = ks[n_inact:]
       mean = sum(act) / n_act
       var = sum((k - mean) ** 2 for k in act) / (n_act - 1)
       return mean, math.sqrt(var / n_act), ks, Hs, flux


   if __name__ == '__main__':
       geom = sys.argv[1]
       size = float(sys.argv[2]); mat = sys.argv[3]
       N, ni, na = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
       mean, sd, ks, Hs, flux = run(geom, size, mat, N, ni, na)
       print(f"{geom}  size={size}  mat={mat}  N={N}  inactive={ni}  active={na}")
       print(f"k_eff = {mean:.6f} +/- {sd:.6f}")
       print("first gens k:", " ".join(f"{k:.6f}" for k in ks[:5]))
       tot = sum(flux)
       print("flux shape:", " ".join(f"{f / tot * len(flux):.4f}" for f in flux))

**Listing —** ``mc/mc_keff.f90``

::

   ! mc_keff.f90 -- analog one-group Monte Carlo k-eigenvalue (power iteration)
   ! Same algorithm and random-number order as mc_keff.py (see that file).
   ! build:  gfortran -O2 -ffp-contract=off rng_mod.f90 mc_keff.f90 -o mc_keff
   ! run  :  ./mc_keff slab 2.256751 PUb 2000 50 250
   program mc_keff
     use rng_mod
     implicit none
     real(dp) :: SIG_T, SIG_F, SIG_C, SIG_S
     character(len=8) :: mat
     real(dp), parameter :: PI = 3.141592653589793_dp
     integer, parameter :: NBINS = 20
     character(len=40) :: geom, arg
     real(dp) :: a, nu, p_s, p_f, kcp, k_prev, k_sum, k_gen, s, db, b, c, xi
     real(dp) :: mean, var, H, flux(NBINS), tot
     real(dp), allocatable :: bank(:,:), nbank(:,:), ks(:)
     real(dp) :: p(3), u(3), rr
     integer :: N, ni, na, nd, gen, i, j, nn, M, cnt(NBINS), maxbank
     logical :: done

     call get_command_argument(1, geom)
     call get_command_argument(2, arg); read(arg,*) a
     call get_command_argument(3, mat)
     call set_material(mat, nu, SIG_F, SIG_C, SIG_S, SIG_T)
     call get_command_argument(4, arg); read(arg,*) N
     call get_command_argument(5, arg); read(arg,*) ni
     call get_command_argument(6, arg); read(arg,*) na
     call rng_seed(1234567_i8)
     nd = 3; if (trim(geom) == 'slab') nd = 1
     p_s = SIG_S/SIG_T ; p_f = (SIG_S+SIG_F)/SIG_T ; kcp = nu*SIG_F/SIG_T
     maxbank = 6*N
     allocate(bank(3,N), nbank(3,maxbank), ks(ni+na))
     bank = 0.0_dp ; flux = 0.0_dp

     ! ---- initial source: uniform in the body ------------------------------
     do i = 1, N
        if (nd == 1) then
           bank(1,i) = a*(2.0_dp*rng() - 1.0_dp)
        else
           rr = a*rng()**(1.0_dp/3.0_dp)
           call iso_dir(u)
           bank(:,i) = rr*u
        end if
     end do

     k_prev = 1.0_dp
     do gen = 1, ni+na
        M = 0 ; k_sum = 0.0_dp
        do i = 1, N
           p = bank(:,i)
           call iso_dir(u)
           done = .false.
           do while (.not. done)
              s = -log(rng())/SIG_T
              if (nd == 1) then
                 if (u(1) > 0.0_dp) then
                    db = (a - p(1))/u(1)
                 else if (u(1) < 0.0_dp) then
                    db = (-a - p(1))/u(1)
                 else
                    db = 1.0e30_dp
                 end if
              else
                 b = sum(p*u) ; c = sum(p*p) - a*a
                 db = -b + sqrt(max(0.0_dp, b*b - c))
              end if
              if (s >= db) exit                          ! leakage
              p(1:nd) = p(1:nd) + s*u(1:nd)
              k_sum = k_sum + kcp                        ! collision estimator
              if (gen > ni) flux(bin_of(p)) = flux(bin_of(p)) + 1.0_dp/SIG_T
              xi = rng()
              if (xi < p_s) then                         ! scatter
                 call iso_dir(u)
              else if (xi < p_f) then                    ! fission
                 nn = int(nu/k_prev + rng())
                 do j = 1, nn
                    M = M + 1
                    if (M > maxbank) stop 'bank overflow'
                    nbank(:,M) = p
                 end do
                 done = .true.
              else                                       ! capture
                 done = .true.
              end if
           end do
        end do
        k_gen = k_sum/real(N,dp)
        cnt = 0
        do i = 1, N
           cnt(bin_of(bank(:,i))) = cnt(bin_of(bank(:,i))) + 1
        end do
        H = 0.0_dp
        do j = 1, NBINS
           if (cnt(j) > 0) H = H - (real(cnt(j),dp)/N)*log(real(cnt(j),dp)/N)/log(2.0_dp)
        end do
        ks(gen) = k_gen
        k_prev = k_gen
        do i = 1, N                                     ! renormalise bank to N
           bank(:,i) = nbank(:, int(rng()*M) + 1)
        end do
     end do

     mean = sum(ks(ni+1:))/na
     var  = sum((ks(ni+1:) - mean)**2)/(na - 1)
     write(*,'(a,a,f10.6,a,a)') trim(geom), '  size=', a, '  mat=', trim(mat)
     write(*,'(a,f10.6,a,f10.6)') 'k_eff = ', mean, ' +/- ', sqrt(var/na)
     write(*,'(a,5f10.6)') 'first gens k:', ks(1:5)
     tot = sum(flux)
     write(*,'(a,20f8.4)') 'flux shape:', flux/tot*NBINS
   contains
     subroutine set_material(name, nu, sf, sc, ss, st)
       ! Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)
       character(len=*), intent(in) :: name
       real(dp), intent(out) :: nu, sf, sc, ss, st
       st = 0.32640_dp
       select case (trim(name))
       case ('PUa') ; nu = 3.24_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp
       case ('PUb') ; nu = 2.84_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp
       case ('Ua')  ; nu = 2.70_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp
       case ('Ub')  ; nu = 2.797101_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp
       case default ; stop 'unknown material'
       end select
     end subroutine set_material

     subroutine iso_dir(v)
       real(dp), intent(out) :: v(3)
       real(dp) :: mu, phi, st
       mu = 2.0_dp*rng() - 1.0_dp
       if (nd == 1) then
          v = (/ mu, 0.0_dp, 0.0_dp /)
       else
          phi = 2.0_dp*PI*rng()
          st = sqrt(max(0.0_dp, 1.0_dp - mu*mu))
          v = (/ st*cos(phi), st*sin(phi), mu /)
       end if
     end subroutine iso_dir

     integer function bin_of(q)
       real(dp), intent(in) :: q(3)
       if (nd == 1) then
          bin_of = min(NBINS, int((q(1)+a)/(2.0_dp*a)*NBINS) + 1)
       else
          bin_of = min(NBINS, int(sqrt(sum(q*q))/a*NBINS) + 1)
       end if
     end function bin_of
   end program mc_keff

**Listing —** ``mc/mc_fixed.py``

::

   #!/usr/bin/env python3
   """mc_fixed.py -- fixed-source Monte Carlo: beam transmission through a slab.

   A unit beam strikes a homogeneous slab 0 < x < T normally (mu = 1).
   Units: Sig_t = 1 (distances in mean free paths), scattering ratio c.
   Tallies: transmission probability Tr and reflection probability Rf.

   mode 'analog'  : survive a collision with probability c (one xi).
   mode 'implicit': implicit capture (survival biasing): w <- c*w at every
                    collision, Russian roulette when w < W_LOW
                    (Lewis & Miller Sec. 7-6; Lux & Koblinger Ch. 6).
   Exact check for c = 0:  Tr = exp(-T).

   usage: python3 mc_fixed.py 2.0 0.9 100000 analog
   """
   import math
   import sys
   from rng import LCG48

   W_LOW, W_SURV = 0.1, 0.5


   def run(T, c, N, mode='analog', seed=987654321):
       r = LCG48(seed)
       s1t = s2t = s1r = s2r = 0.0
       for _ in range(N):
           x, mu, w = 0.0, 1.0, 1.0
           tr = rf = 0.0
           while True:
               s = -math.log(r.next())
               xn = x + s * mu
               if xn >= T:
                   tr = w
                   break
               if xn <= 0.0:
                   rf = w
                   break
               x = xn
               if mode == 'analog':
                   if r.next() >= c:
                       break                       # absorbed
               else:
                   w *= c                          # survival biasing
                   if w < W_LOW:                   # Russian roulette
                       if r.next() < w / W_SURV:
                           w = W_SURV
                       else:
                           break
               mu = 2.0 * r.next() - 1.0           # isotropic scattering
           s1t += tr; s2t += tr * tr
           s1r += rf; s2r += rf * rf
       mt, mr = s1t / N, s1r / N
       st = math.sqrt(max(0.0, (s2t / N - mt * mt) / (N - 1)))
       sr = math.sqrt(max(0.0, (s2r / N - mr * mr) / (N - 1)))
       return mt, st, mr, sr


   if __name__ == '__main__':
       T, c, N = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
       mode = sys.argv[4] if len(sys.argv) > 4 else 'analog'
       mt, st, mr, sr = run(T, c, N, mode)
       print(f"T={T} c={c} N={N} mode={mode}")
       print(f"transmission = {mt:.6f} +/- {st:.6f}")
       print(f"reflection   = {mr:.6f} +/- {sr:.6f}")
       if c == 0.0:
           print(f"exact Tr     = {math.exp(-T):.6f}")

**Listing —** ``mc/mc_fixed.f90``

::

   ! mc_fixed.f90 -- fixed-source MC beam transmission through a slab
   ! Same algorithm and random-number order as mc_fixed.py.
   ! build: gfortran -O2 -ffp-contract=off rng_mod.f90 mc_fixed.f90 -o mc_fixed
   ! run  : ./mc_fixed 2.0 0.9 100000 analog
   program mc_fixed
     use rng_mod
     implicit none
     real(dp), parameter :: W_LOW = 0.1_dp, W_SURV = 0.5_dp
     character(len=40) :: arg, mode
     real(dp) :: T, c, x, xn, mu, w, s, tr, rf, s1t, s2t, s1r, s2r, mt, mr, st, sr
     integer :: N, h

     call get_command_argument(1, arg); read(arg,*) T
     call get_command_argument(2, arg); read(arg,*) c
     call get_command_argument(3, arg); read(arg,*) N
     mode = 'analog'
     if (command_argument_count() > 3) call get_command_argument(4, mode)
     call rng_seed(987654321_i8)
     s1t = 0; s2t = 0; s1r = 0; s2r = 0

     do h = 1, N
        x = 0.0_dp ; mu = 1.0_dp ; w = 1.0_dp ; tr = 0.0_dp ; rf = 0.0_dp
        do
           s  = -log(rng())
           xn = x + s*mu
           if (xn >= T)   then ; tr = w ; exit ; end if
           if (xn <= 0.0_dp) then ; rf = w ; exit ; end if
           x = xn
           if (trim(mode) == 'analog') then
              if (rng() >= c) exit                     ! absorbed
           else
              w = w*c                                  ! survival biasing
              if (w < W_LOW) then                      ! Russian roulette
                 if (rng() < w/W_SURV) then
                    w = W_SURV
                 else
                    exit
                 end if
              end if
           end if
           mu = 2.0_dp*rng() - 1.0_dp                  ! isotropic scattering
        end do
        s1t = s1t + tr ; s2t = s2t + tr*tr
        s1r = s1r + rf ; s2r = s2r + rf*rf
     end do
     mt = s1t/N ; mr = s1r/N
     st = sqrt(max(0.0_dp, (s2t/N - mt*mt)/(N-1)))
     sr = sqrt(max(0.0_dp, (s2r/N - mr*mr)/(N-1)))
     write(*,'(a,f6.3,a,f6.3,a,i9,2a)') 'T=', T, ' c=', c, ' N=', N, ' mode=', trim(mode)
     write(*,'(a,f10.6,a,f10.6)') 'transmission = ', mt, ' +/- ', st
     write(*,'(a,f10.6,a,f10.6)') 'reflection   = ', mr, ' +/- ', sr
     if (c == 0.0_dp) write(*,'(a,f10.6)') 'exact Tr     = ', exp(-T)
   end program mc_fixed

**Listing —** ``mc/vmc_h.py``

::

   #!/usr/bin/env python3
   """vmc_h.py -- variational Monte Carlo for the hydrogen ground state.

   Atomic units (hbar = m_e = e = 1): H = -1/2 nabla^2 - 1/r,  E_1 = -1/2 hartree.
   Trial function  psi_a(r) = exp(-alpha r).
   Local energy    E_L(r)   = (H psi)/psi = -alpha^2/2 + (alpha - 1)/r.
   Exact variational energy E(alpha) = alpha^2/2 - alpha   (minimum -1/2 at alpha=1,
   where psi_a is the exact eigenfunction and Var(E_L) = 0: zero-variance property).

   Sampling of |psi|^2 by the Metropolis (M(RT)^2) algorithm
   (Metropolis et al. 1953; Kalos & Whitlock 2008, Secs. 3.7 and 8.1):
     trial move  r' = r + delta*(xi - 1/2) in each Cartesian direction,
     accept with probability min(1, |psi(r')|^2 / |psi(r)|^2).
   Errors from blocking (batch means) because successive samples are correlated.

   usage: python3 vmc_h.py 0.9 1.0 200000 20000 50
          (alpha, step delta, n_steps, n_equil, n_blocks)
   """
   import math
   import sys
   from rng import LCG48


   def run(alpha, delta, n_steps, n_eq, n_blocks, seed=24680):
       r = LCG48(seed)
       x, y, z = 0.5, 0.5, 0.5
       rr = math.sqrt(x*x + y*y + z*z)
       acc = 0
       samples = []
       for step in range(n_eq + n_steps):
           xn = x + delta * (r.next() - 0.5)
           yn = y + delta * (r.next() - 0.5)
           zn = z + delta * (r.next() - 0.5)
           rn = math.sqrt(xn*xn + yn*yn + zn*zn)
           ratio = math.exp(-2.0 * alpha * (rn - rr))     # |psi(r')|^2/|psi(r)|^2
           if r.next() < ratio:
               x, y, z, rr = xn, yn, zn, rn
               if step >= n_eq:
                   acc += 1
           if step >= n_eq:
               samples.append(-0.5 * alpha * alpha + (alpha - 1.0) / rr)
       n = len(samples)
       mean = sum(samples) / n
       var = sum((e - mean) ** 2 for e in samples) / (n - 1)
       bs = n // n_blocks
       bm = [sum(samples[i*bs:(i+1)*bs]) / bs for i in range(n_blocks)]
       bmean = sum(bm) / n_blocks
       berr = math.sqrt(sum((b - bmean) ** 2 for b in bm) / (n_blocks * (n_blocks - 1)))
       naive = math.sqrt(var / n)
       return mean, berr, naive, var, acc / n_steps, samples


   if __name__ == '__main__':
       alpha, delta = float(sys.argv[1]), float(sys.argv[2])
       ns, neq, nb = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
       mean, berr, naive, var, acc, _ = run(alpha, delta, ns, neq, nb)
       print(f"alpha={alpha} delta={delta} steps={ns}")
       print(f"E_var   = {mean:.6f} +/- {berr:.6f} (blocking)   naive +/- {naive:.6f}")
       print(f"exact   = {alpha*alpha/2 - alpha:.6f}   Var(E_L) = {var:.6f}   acceptance = {acc:.3f}")

**Listing —** ``mc/vmc_h.f90``

::

   ! vmc_h.f90 -- variational Monte Carlo for the hydrogen ground state
   ! Same algorithm and random-number order as vmc_h.py (see that file).
   ! build: gfortran -O2 -ffp-contract=off rng_mod.f90 vmc_h.f90 -o vmc_h
   ! run  : ./vmc_h 0.9 1.0 200000 20000 50
   program vmc_h
     use rng_mod
     implicit none
     character(len=40) :: arg
     real(dp) :: alpha, delta, x, y, z, rr, xn, yn, zn, rn, ratio, mean, var, el
     real(dp) :: bmean, berr, naive, s1, s2
     real(dp), allocatable :: samples(:), bm(:)
     integer :: ns, neq, nb, step, acc, n, bs, i

     call get_command_argument(1, arg); read(arg,*) alpha
     call get_command_argument(2, arg); read(arg,*) delta
     call get_command_argument(3, arg); read(arg,*) ns
     call get_command_argument(4, arg); read(arg,*) neq
     call get_command_argument(5, arg); read(arg,*) nb
     call rng_seed(24680_i8)
     allocate(samples(ns), bm(nb))
     x = 0.5_dp; y = 0.5_dp; z = 0.5_dp
     rr = sqrt(x*x + y*y + z*z) ; acc = 0 ; n = 0
     do step = 0, neq + ns - 1
        xn = x + delta*(rng() - 0.5_dp)
        yn = y + delta*(rng() - 0.5_dp)
        zn = z + delta*(rng() - 0.5_dp)
        rn = sqrt(xn*xn + yn*yn + zn*zn)
        ratio = exp(-2.0_dp*alpha*(rn - rr))         ! |psi(r')|^2/|psi(r)|^2
        if (rng() < ratio) then
           x = xn; y = yn; z = zn; rr = rn
           if (step >= neq) acc = acc + 1
        end if
        if (step >= neq) then
           n = n + 1
           samples(n) = -0.5_dp*alpha*alpha + (alpha - 1.0_dp)/rr   ! local energy
        end if
     end do
     mean = sum(samples)/n
     var  = sum((samples - mean)**2)/(n - 1)
     bs = n/nb
     do i = 1, nb
        bm(i) = sum(samples((i-1)*bs+1:i*bs))/bs
     end do
     bmean = sum(bm)/nb
     berr  = sqrt(sum((bm - bmean)**2)/(nb*(nb - 1)))
     naive = sqrt(var/n)
     write(*,'(a,f6.3,a,f6.3,a,i9)') 'alpha=', alpha, ' delta=', delta, ' steps=', ns
     write(*,'(a,f10.6,a,f10.6,a,f10.6)') 'E_var   = ', mean, ' +/- ', berr, &
          ' (blocking)   naive +/- ', naive
     write(*,'(a,f10.6,a,f10.6,a,f6.3)') 'exact   = ', alpha*alpha/2 - alpha, &
          '   Var(E_L) = ', var, '   acceptance = ', real(acc,dp)/ns
   end program vmc_h

C.2 Deterministic (Chapter 2 and Appendix B)
--------------------------------------------

**Listing —** ``det/sn_slab.py``

::

   #!/usr/bin/env python3
   """sn_slab.py -- one-group discrete-ordinates (S_N) solver in slab geometry.

     mu dpsi/dx + Sig_t psi = (Sig_s phi + Q)/2 ,   phi = sum_n w_n psi_n ,  sum w_n = 2

   Angle   : Gauss-Legendre S_N quadrature (nodes = roots of P_N, Newton iteration)
   Space   : diamond difference (DD), optional set-to-zero negative-flux fix-up
   Inner   : source iteration (SI), optional (inconsistent) diffusion synthetic
             acceleration (DSA) with a cell-centred diffusion correction
   Outer   : power iteration for the k-eigenvalue
   Beam    : first-collision source for a normally incident beam

   References: Lewis & Miller (1984) Secs. 2-4, 3-2, 3-3, 3-5;
               Adams & Larsen (2002) Secs. 2-3.

   usage:
     python3 sn_slab.py keff  2.256751 16 200 gl PUb    (half-thickness, N, cells, gl|dgl, material)
     python3 sn_slab.py beam  2.0 0.9 16 200              (T [mfp], c, N, cells)
     python3 sn_slab.py fixed 100 0.99 8 1000 dsa         (L [mfp], c, N, cells, si|dsa)
   """
   import math
   import sys

   MATERIALS = {   # Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)
       'PUa': dict(nu=3.24, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
       'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
       'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
       'Ub':  dict(nu=2.797101, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
   }


   # ---------------------------------------------------------------- quadrature
   def gauss_legendre(N):
       """Nodes/weights on [-1,1] by Newton iteration on P_N (recurrence 18.9.1 of DLMF)."""
       mu, w = [0.0] * N, [0.0] * N
       for i in range(N):
           x = math.cos(math.pi * (i + 0.75) / (N + 0.5))     # initial guess
           for _ in range(100):
               p0, p1 = 1.0, x
               for n in range(2, N + 1):
                   p0, p1 = p1, ((2 * n - 1) * x * p1 - (n - 1) * p0) / n
               dp = N * (x * p1 - p0) / (x * x - 1.0)
               dx = p1 / dp
               x -= dx
               if abs(dx) < 1e-15:
                   break
           mu[i] = x
           w[i] = 2.0 / ((1.0 - x * x) * dp * dp)
       order = sorted(range(N), key=lambda k: mu[k])
       return [mu[k] for k in order], [w[k] for k in order]


   def double_gauss(N):
       """Double-Gauss (DP_{N/2-1}) set: Gauss-Legendre of order N/2 on each half-range
       [-1,0] and [0,1]; integrates half-range moments exactly (Lewis & Miller Sec. 3-2)."""
       m, w = gauss_legendre(N // 2)
       pos = [0.5 * (x + 1.0) for x in m]
       wp = [0.5 * v for v in w]
       return [-x for x in reversed(pos)] + pos, list(reversed(wp)) + wp


   def quadrature(N, kind='gl'):
       return double_gauss(N) if kind == 'dgl' else gauss_legendre(N)


   # ---------------------------------------------------------------- transport sweep
   def sweep(nx, dx, sig_t, q_ang, mu, w, left_bc, fixup=False):
       """One DD sweep.  q_ang[i] = total isotropic angular source in cell i.
       Returns cell scalar flux, edge scalar flux, right-going current at x=L,
       left-going current at x=0 and number of negative fluxes encountered."""
       N = len(mu)
       phi = [0.0] * nx
       phie = [0.0] * (nx + 1)
       psi_left_out = [0.0] * N
       nneg = 0
       J_right = J_left = 0.0
       # mu < 0 : right -> left (vacuum at x = L)
       for n in range(N // 2):
           am = abs(mu[n])
           c2 = 2.0 * am / dx
           pin = 0.0
           phie[nx] += w[n] * pin
           for i in range(nx - 1, -1, -1):
               pc = (q_ang[i] + c2 * pin) / (sig_t + c2)
               pout = 2.0 * pc - pin
               if pout < 0.0:
                   nneg += 1
                   if fixup:
                       pout = 0.0
                       pc = (q_ang[i] + am * pin / dx) / sig_t
               phi[i] += w[n] * pc
               phie[i] += w[n] * pout
               pin = pout
           psi_left_out[n] = pin
           J_left += w[n] * am * pin
       # mu > 0 : left -> right
       for n in range(N // 2, N):
           am = mu[n]
           c2 = 2.0 * am / dx
           pin = psi_left_out[N - 1 - n] if left_bc == 'reflect' else 0.0
           phie[0] += w[n] * pin
           for i in range(nx):
               pc = (q_ang[i] + c2 * pin) / (sig_t + c2)
               pout = 2.0 * pc - pin
               if pout < 0.0:
                   nneg += 1
                   if fixup:
                       pout = 0.0
                       pc = (q_ang[i] + am * pin / dx) / sig_t
               phi[i] += w[n] * pc
               phie[i + 1] += w[n] * pout
               pin = pout
           J_right += w[n] * am * pin
       return phi, phie, J_right, J_left, nneg


   # ---------------------------------------------------------------- diffusion (DSA)
   def thomas(a, b, c, d):
       n = len(d)
       cp, dp = [0.0] * n, [0.0] * n
       cp[0], dp[0] = c[0] / b[0], d[0] / b[0]
       for i in range(1, n):
           m = b[i] - a[i] * cp[i - 1]
           cp[i] = c[i] / m if i < n - 1 else 0.0
           dp[i] = (d[i] - a[i] * dp[i - 1]) / m
       x = [0.0] * n
       x[-1] = dp[-1]
       for i in range(n - 2, -1, -1):
           x[i] = dp[i] - cp[i] * x[i + 1]
       return x


   def diffusion_correction(nx, dx, sig_t, sig_a, R, left_bc):
       """Solve -d/dx D df/dx + Sig_a f = R, cell-centred FD, Marshak vacuum BC."""
       D = 1.0 / (3.0 * sig_t)
       cc = D / dx ** 2
       a, b, c = [-cc] * nx, [2 * cc + sig_a] * nx, [-cc] * nx
       gb = (2.0 * D / dx) * 0.5 / (0.5 + 2.0 * D / dx) / dx   # vacuum-boundary leakage coeff
       b[-1] = cc + sig_a + gb
       b[0] = (cc + sig_a) if left_bc == 'reflect' else (cc + sig_a + gb)
       a[0] = 0.0
       c[-1] = 0.0
       return thomas(a, b, c, R)


   # ---------------------------------------------------------------- solvers
   def source_iteration(nx, dx, sig_t, sig_s, S, mu, w, left_bc='vacuum',
                        dsa=False, tol=1e-10, maxit=100000, fixup=False):
       """Inner iterations for a fixed isotropic source S (per cell).
       Returns phi, phie, J_right, J_left, iterations, spectral radius estimate."""
       phi = [0.0] * nx
       err_old, rho = None, 0.0
       for it in range(1, maxit + 1):
           q = [0.5 * (sig_s * phi[i] + S[i]) for i in range(nx)]
           phih, phie, Jr, Jl, _ = sweep(nx, dx, sig_t, q, mu, w, left_bc, fixup)
           if dsa:
               R = [sig_s * (phih[i] - phi[i]) for i in range(nx)]
               f = diffusion_correction(nx, dx, sig_t, sig_t - sig_s, R, left_bc)
               phin = [phih[i] + f[i] for i in range(nx)]
           else:
               phin = phih
           err = max(abs(phin[i] - phi[i]) for i in range(nx))
           if err_old is not None and err_old > 0:
               rho = err / err_old
           err_old = err
           phi = phin
           scale = max(abs(v) for v in phi) or 1.0
           if err < tol * scale:
               break
       return phi, phie, Jr, Jl, it, rho


   def power_iteration(nx, dx, sig_t, sig_s, nusig_f, mu, w, left_bc='reflect',
                       tol=1e-10, dsa=False):
       phi = [1.0] * nx
       k = 1.0
       outer = inner = 0
       for outer in range(1, 2000):
           S = [nusig_f * phi[i] / k for i in range(nx)]
           phin, phie, _, _, it, _ = source_iteration(nx, dx, sig_t, sig_s, S, mu, w,
                                                       left_bc, dsa=dsa, tol=tol * 0.1)
           inner += it
           kn = k * sum(phin) / sum(phi)
           dk = abs(kn - k)
           k, phi = kn, phin
           if dk < tol and outer > 2:
               break
       return k, phi, phie, outer, inner


   def cell_avg_exp(x0, x1):
       return (math.exp(-x0) - math.exp(-x1)) / (x1 - x0)


   # ---------------------------------------------------------------- main
   if __name__ == '__main__':
       mode = sys.argv[1]
       if mode == 'keff':
           a, N, nx = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
           kind = sys.argv[5] if len(sys.argv) > 5 else 'gl'
           mat = sys.argv[6] if len(sys.argv) > 6 else 'PUb'
           m_ = MATERIALS[mat]
           nu, sig_t, sig_s, sig_f = m_['nu'], m_['st'], m_['ss'], m_['sf']
           mu, w = quadrature(N, kind)
           dx = a / nx
           k, phi, phie, no, ni = power_iteration(nx, dx, sig_t, sig_s, nu * sig_f, mu, w)
           print(f"S{N}-{kind}  cells={nx}  k_eff = {k:.8f}   outer={no} inner={ni}")
           ratios = []
           for f in (0.25, 0.5, 0.75, 1.0):
               j = f * nx
               jl = int(j)
               val = phie[jl] if jl == j else phie[jl] + (j - jl) * (phie[jl + 1] - phie[jl])
               ratios.append(val / phie[0])
           print("phi(r)/phi(0) at r/rc = .25 .5 .75 1 :", " ".join(f"{v:.7f}" for v in ratios))
       elif mode == 'beam':
           T, c, N, nx = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
           mu, w = gauss_legendre(N)
           dx = T / nx
           S = [c * cell_avg_exp(i * dx, (i + 1) * dx) for i in range(nx)]   # first-collision source
           phi, phie, Jr, Jl, it, rho = source_iteration(nx, dx, 1.0, c, S, mu, w, 'vacuum')
           print(f"S{N} cells={nx}  transmission = {math.exp(-T) + Jr:.6f}  "
                 f"reflection = {Jl:.6f}  (SI its={it})")
       elif mode == 'fixed':
           L, c, N, nx = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
           dsa = len(sys.argv) > 6 and sys.argv[6] == 'dsa'
           mu, w = gauss_legendre(N)
           dx = L / nx
           phi, phie, Jr, Jl, it, rho = source_iteration(nx, dx, 1.0, c, [1.0] * nx, mu, w,
                                                         'vacuum', dsa=dsa, tol=1e-8)
           print(f"S{N} cells={nx} c={c} {'DSA' if dsa else 'SI '}  iterations={it}  "
                 f"spectral radius ~ {rho:.4f}   phi(mid) = {phi[nx // 2]:.6f}")

**Listing —** ``det/sn_slab.f90``

::

   ! sn_slab.f90 -- one-group discrete-ordinates (S_N) solver in slab geometry
   ! Same algorithms as sn_slab.py: Gauss-Legendre / double-Gauss quadrature,
   ! diamond difference, source iteration (+ inconsistent DSA), power iteration,
   ! first-collision source for a normally incident beam.
   ! build: gfortran -O2 sn_slab.f90 -o sn_slab
   ! run  : ./sn_slab keff 2.256751 16 200 gl PUb
   !        ./sn_slab beam 2.0 0.9 16 200
   !        ./sn_slab fixed 100 0.99 8 1000 dsa
   module sn_mod
     implicit none
     integer, parameter :: dp = kind(1.0d0)
     real(dp), parameter :: PI = 3.141592653589793_dp
   contains
     subroutine set_material(name, nu, sf, sc, ss, st)
       ! Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)
       character(len=*), intent(in) :: name
       real(dp), intent(out) :: nu, sf, sc, ss, st
       st = 0.32640_dp
       select case (trim(name))
       case ('PUa') ; nu = 3.24_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp
       case ('PUb') ; nu = 2.84_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp
       case ('Ua')  ; nu = 2.70_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp
       case ('Ub')  ; nu = 2.797101_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp
       case default ; stop 'unknown material'
       end select
     end subroutine set_material

     subroutine gauss_legendre(N, mu, w)
       integer, intent(in) :: N
       real(dp), intent(out) :: mu(N), w(N)
       real(dp) :: x, p0, p1, p2, dpn, dx, tm, tw
       integer :: i, j, n2, it
       do i = 1, N
          x = cos(PI*(i - 1 + 0.75_dp)/(N + 0.5_dp))
          do it = 1, 100
             p0 = 1.0_dp ; p1 = x
             do n2 = 2, N
                p2 = ((2*n2 - 1)*x*p1 - (n2 - 1)*p0)/n2
                p0 = p1 ; p1 = p2
             end do
             dpn = N*(x*p1 - p0)/(x*x - 1.0_dp)
             dx = p1/dpn ; x = x - dx
             if (abs(dx) < 1.0e-15_dp) exit
          end do
          mu(i) = x ; w(i) = 2.0_dp/((1.0_dp - x*x)*dpn*dpn)
       end do
       do i = 1, N - 1                       ! sort ascending
          do j = i + 1, N
             if (mu(j) < mu(i)) then
                tm = mu(i); mu(i) = mu(j); mu(j) = tm
                tw = w(i);  w(i)  = w(j);  w(j)  = tw
             end if
          end do
       end do
     end subroutine gauss_legendre

     subroutine quadrature(N, kind, mu, w)
       integer, intent(in) :: N
       character(len=*), intent(in) :: kind
       real(dp), intent(out) :: mu(N), w(N)
       real(dp) :: m(N/2), v(N/2)
       integer :: i, h
       if (trim(kind) == 'dgl') then          ! double-Gauss
          h = N/2
          call gauss_legendre(h, m, v)
          do i = 1, h
             mu(h + i) = 0.5_dp*(m(i) + 1.0_dp) ; w(h + i) = 0.5_dp*v(i)
             mu(h + 1 - i) = -mu(h + i)          ; w(h + 1 - i) = w(h + i)
          end do
       else
          call gauss_legendre(N, mu, w)
       end if
     end subroutine quadrature

     subroutine sweep(nx, dx, sig_t, q, N, mu, w, reflect, phi, phie, Jr, Jl)
       integer, intent(in) :: nx, N
       real(dp), intent(in) :: dx, sig_t, q(nx), mu(N), w(N)
       logical, intent(in) :: reflect
       real(dp), intent(out) :: phi(nx), phie(0:nx), Jr, Jl
       real(dp) :: pin, pout, pc, c2, am, psl(N)
       integer :: m, i
       phi = 0.0_dp ; phie = 0.0_dp ; Jr = 0.0_dp ; Jl = 0.0_dp ; psl = 0.0_dp
       do m = 1, N/2                         ! mu < 0, right -> left
          am = abs(mu(m)) ; c2 = 2.0_dp*am/dx ; pin = 0.0_dp
          do i = nx, 1, -1
             pc = (q(i) + c2*pin)/(sig_t + c2)
             pout = 2.0_dp*pc - pin
             phi(i) = phi(i) + w(m)*pc
             phie(i-1) = phie(i-1) + w(m)*pout
             pin = pout
          end do
          psl(m) = pin ; Jl = Jl + w(m)*am*pin
       end do
       do m = N/2 + 1, N                     ! mu > 0, left -> right
          am = mu(m) ; c2 = 2.0_dp*am/dx
          pin = 0.0_dp
          if (reflect) pin = psl(N + 1 - m)
          phie(0) = phie(0) + w(m)*pin
          do i = 1, nx
             pc = (q(i) + c2*pin)/(sig_t + c2)
             pout = 2.0_dp*pc - pin
             phi(i) = phi(i) + w(m)*pc
             phie(i) = phie(i) + w(m)*pout
             pin = pout
          end do
          Jr = Jr + w(m)*am*pin
       end do
     end subroutine sweep

     subroutine thomas(n, a, b, c, d, x)
       integer, intent(in) :: n
       real(dp), intent(in) :: a(n), b(n), c(n), d(n)
       real(dp), intent(out) :: x(n)
       real(dp) :: cp(n), dpp(n), m
       integer :: i
       cp(1) = c(1)/b(1) ; dpp(1) = d(1)/b(1)
       do i = 2, n
          m = b(i) - a(i)*cp(i-1)
          cp(i) = c(i)/m ; dpp(i) = (d(i) - a(i)*dpp(i-1))/m
       end do
       x(n) = dpp(n)
       do i = n - 1, 1, -1
          x(i) = dpp(i) - cp(i)*x(i+1)
       end do
     end subroutine thomas

     subroutine dsa_correction(nx, dx, sig_t, sig_a, R, reflect, f)
       integer, intent(in) :: nx
       real(dp), intent(in) :: dx, sig_t, sig_a, R(nx)
       logical, intent(in) :: reflect
       real(dp), intent(out) :: f(nx)
       real(dp) :: a(nx), b(nx), c(nx), D, cc, gb
       D = 1.0_dp/(3.0_dp*sig_t) ; cc = D/dx**2
       gb = (2.0_dp*D/dx)*0.5_dp/(0.5_dp + 2.0_dp*D/dx)/dx
       a = -cc ; b = 2.0_dp*cc + sig_a ; c = -cc
       b(nx) = cc + sig_a + gb
       if (reflect) then
          b(1) = cc + sig_a
       else
          b(1) = cc + sig_a + gb
       end if
       a(1) = 0.0_dp ; c(nx) = 0.0_dp
       call thomas(nx, a, b, c, R, f)
     end subroutine dsa_correction

     subroutine source_iteration(nx, dx, sig_t, sig_s, S, N, mu, w, reflect, dsa, tol, &
                                 phi, phie, Jr, Jl, its, rho)
       integer, intent(in) :: nx, N
       real(dp), intent(in) :: dx, sig_t, sig_s, S(nx), mu(N), w(N), tol
       logical, intent(in) :: reflect, dsa
       real(dp), intent(inout) :: phi(nx)
       real(dp), intent(out) :: phie(0:nx), Jr, Jl, rho
       integer, intent(out) :: its
       real(dp) :: q(nx), phih(nx), f(nx), err, err_old
       err_old = -1.0_dp ; rho = 0.0_dp ; phi = 0.0_dp
       do its = 1, 100000
          q = 0.5_dp*(sig_s*phi + S)
          call sweep(nx, dx, sig_t, q, N, mu, w, reflect, phih, phie, Jr, Jl)
          if (dsa) then
             call dsa_correction(nx, dx, sig_t, sig_t - sig_s, sig_s*(phih - phi), reflect, f)
             phih = phih + f
          end if
          err = maxval(abs(phih - phi))
          if (err_old > 0.0_dp) rho = err/err_old
          err_old = err
          phi = phih
          if (err < tol*max(maxval(abs(phi)), 1.0e-300_dp)) exit
       end do
     end subroutine source_iteration
   end module sn_mod

   program sn_slab
     use sn_mod
     implicit none
     character(len=40) :: mode, arg, kind
     real(dp) :: a, T, c, L, dx, k, kn, dk, Jr, Jl, rho, nu, frac, jj, val
     real(dp) :: SIG_T, SIG_S, SIG_F, SIG_C
     character(len=8) :: mat
     real(dp), allocatable :: mu(:), w(:), phi(:), phin(:), phie(:), S(:)
     integer :: N, nx, its, outer, inner, i, jlo
     logical :: dsa

     call get_command_argument(1, mode)
     select case (trim(mode))
     case ('keff')
        call get_command_argument(2, arg); read(arg,*) a
        call get_command_argument(3, arg); read(arg,*) N
        call get_command_argument(4, arg); read(arg,*) nx
        kind = 'gl'; if (command_argument_count() > 4) call get_command_argument(5, kind)
        mat = 'PUb'; if (command_argument_count() > 5) call get_command_argument(6, mat)
        call set_material(mat, nu, SIG_F, SIG_C, SIG_S, SIG_T)
        allocate(mu(N), w(N), phi(nx), phin(nx), phie(0:nx), S(nx))
        call quadrature(N, kind, mu, w)
        dx = a/nx ; phi = 1.0_dp ; k = 1.0_dp ; inner = 0
        do outer = 1, 2000
           S = nu*SIG_F*phi/k
           call source_iteration(nx, dx, SIG_T, SIG_S, S, N, mu, w, .true., .false., &
                                 1.0e-11_dp, phin, phie, Jr, Jl, its, rho)
           inner = inner + its
           kn = k*sum(phin)/sum(phi) ; dk = abs(kn - k)
           k = kn ; phi = phin
           if (dk < 1.0e-10_dp .and. outer > 2) exit
        end do
        write(*,'(a,i0,a,a,a,i0,a,f12.8,a,i0,a,i0)') 'S', N, '-', trim(kind), '  cells=', nx, &
             '  k_eff = ', k, '   outer=', outer, ' inner=', inner
        write(*,'(a)', advance='no') 'phi(r)/phi(0) at r/rc = .25 .5 .75 1 :'
        do i = 1, 4
           frac = 0.25_dp*i ; jj = frac*nx ; jlo = int(jj)
           if (real(jlo,dp) == jj) then
              val = phie(jlo)
           else
              val = phie(jlo) + (jj - jlo)*(phie(jlo+1) - phie(jlo))
           end if
           write(*,'(f10.7)', advance='no') val/phie(0)
        end do
        write(*,*)
     case ('beam')
        call get_command_argument(2, arg); read(arg,*) T
        call get_command_argument(3, arg); read(arg,*) c
        call get_command_argument(4, arg); read(arg,*) N
        call get_command_argument(5, arg); read(arg,*) nx
        allocate(mu(N), w(N), phi(nx), phie(0:nx), S(nx))
        call gauss_legendre(N, mu, w)
        dx = T/nx
        do i = 1, nx                         ! first-collision source
           S(i) = c*(exp(-(i-1)*dx) - exp(-i*dx))/dx
        end do
        call source_iteration(nx, dx, 1.0_dp, c, S, N, mu, w, .false., .false., 1.0e-10_dp, &
                              phi, phie, Jr, Jl, its, rho)
        write(*,'(a,i0,a,i0,a,f10.6,a,f10.6,a,i0,a)') 'S', N, ' cells=', nx, &
             '  transmission = ', exp(-T) + Jr, '  reflection = ', Jl, '  (SI its=', its, ')'
     case ('fixed')
        call get_command_argument(2, arg); read(arg,*) L
        call get_command_argument(3, arg); read(arg,*) c
        call get_command_argument(4, arg); read(arg,*) N
        call get_command_argument(5, arg); read(arg,*) nx
        dsa = .false.
        if (command_argument_count() > 5) then
           call get_command_argument(6, arg); dsa = (trim(arg) == 'dsa')
        end if
        allocate(mu(N), w(N), phi(nx), phie(0:nx), S(nx))
        call gauss_legendre(N, mu, w)
        dx = L/nx ; S = 1.0_dp
        call source_iteration(nx, dx, 1.0_dp, c, S, N, mu, w, .false., dsa, 1.0e-8_dp, &
                              phi, phie, Jr, Jl, its, rho)
        write(*,'(a,i0,a,i0,a,f5.3,a,l1,a,i0,a,f7.4,a,f12.6)') 'S', N, ' cells=', nx, ' c=', c, &
             ' DSA=', dsa, '  iterations=', its, '  spectral radius ~ ', rho, &
             '   phi(mid) = ', phi(nx/2 + 1)
     end select
   end program sn_slab

**Listing —** ``det/diff1d.py``

::

   #!/usr/bin/env python3
   """diff1d.py -- one-group diffusion k-eigenvalue, slab or sphere, finite volume.

     -1/r^m d/dr ( r^m D dphi/dr ) + Sig_a phi = (1/k) nu Sig_f phi ,
     m = 0 (slab, symmetry at r = 0) or m = 2 (sphere),
     Marshak vacuum condition  phi/2 + D dphi/dr = 0  at the outer surface.

   Exact eigenvalue of this *diffusion* model (reference for the discretisation):
     slab   : phi = cos(Bx),     tan(B a) = 1/(2 D B)
     sphere : phi = sin(Br)/r,   1 - B R cot(B R) = R/(2D)
     k = nu Sig_f / (Sig_a + D B^2)        (Duderstadt & Hamilton 1976, Ch. 5)

   Eigen-spectrum (Python only): all k_n from the generalised eigenproblem
     A phi = (1/k) F phi  -> dominance ratio k_1/k_0 governs power-iteration speed.

   usage: python3 diff1d.py slab 2.256751 PUb 400
          python3 diff1d.py sphere 7.428998 Ua 400
   """
   import math
   import sys

   MATERIALS = {   # Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)
       'PUa': dict(nu=3.24, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
       'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
       'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
       'Ub':  dict(nu=2.797101, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
   }

   SIG_T = SIG_F = SIG_A = D = NU = None


   def set_material(name):
       global SIG_T, SIG_F, SIG_A, D, NU
       m = MATERIALS[name]
       SIG_T, SIG_F, SIG_A, NU = m['st'], m['sf'], m['sf'] + m['sc'], m['nu']
       D = 1.0 / (3.0 * SIG_T)
       return NU


   def thomas(a, b, c, d):
       n = len(d)
       cp, dp = [0.0] * n, [0.0] * n
       cp[0], dp[0] = c[0] / b[0], d[0] / b[0]
       for i in range(1, n):
           m = b[i] - a[i] * cp[i - 1]
           cp[i] = c[i] / m
           dp[i] = (d[i] - a[i] * dp[i - 1]) / m
       x = [0.0] * n
       x[-1] = dp[-1]
       for i in range(n - 2, -1, -1):
           x[i] = dp[i] - cp[i] * x[i + 1]
       return x


   def build(geom, R, nx):
       h = R / nx
       m = 0 if geom == 'slab' else 2
       re = [i * h for i in range(nx + 1)]
       area = [r ** m for r in re]                                  # (4 pi dropped)
       vol = [(re[i + 1] ** (m + 1) - re[i] ** (m + 1)) / (m + 1) for i in range(nx)]
       a, b, c = [0.0] * nx, [0.0] * nx, [0.0] * nx
       for i in range(nx):
           b[i] = SIG_A * vol[i]
           if i > 0:
               t = D * area[i] / h
               a[i] = -t
               b[i] += t
           if i < nx - 1:
               t = D * area[i + 1] / h
               c[i] = -t
               b[i] += t
       # Marshak vacuum: J = phi_s/2, phi_s from half-cell gradient
       g = (2.0 * D / h) * 0.5 / (0.5 + 2.0 * D / h)
       b[-1] += g * area[nx]
       return a, b, c, vol, h


   def power(geom, R, nu, nx, tol=1e-12):
       a, b, c, vol, h = build(geom, R, nx)
       phi = [1.0] * nx
       k = 1.0
       for it in range(1, 100000):
           src = [nu * SIG_F * phi[i] * vol[i] / k for i in range(nx)]
           phin = thomas(a, b, c, src)
           fo = sum(nu * SIG_F * phi[i] * vol[i] for i in range(nx))
           fn = sum(nu * SIG_F * phin[i] * vol[i] for i in range(nx))
           kn = k * fn / fo
           if abs(kn - k) < tol:
               k, phi = kn, phin
               break
           k, phi = kn, phin
       return k, phi, it


   def exact(geom, R, nu):
       if geom == 'slab':
           f = lambda B: math.tan(B * R) - 1.0 / (2 * D * B)
           lo, hi = 1e-9, math.pi / (2 * R) - 1e-12
       else:
           f = lambda B: 1.0 - B * R / math.tan(B * R) - R / (2 * D)
           lo, hi = 1e-9, math.pi / R - 1e-12
       for _ in range(200):
           mid = 0.5 * (lo + hi)
           if f(lo) * f(mid) <= 0:
               hi = mid
           else:
               lo = mid
       B = 0.5 * (lo + hi)
       return nu * SIG_F / (SIG_A + D * B * B), B


   def spectrum(geom, R, nu, nx, nmodes=4):
       import numpy as np
       a, b, c, vol, h = build(geom, R, nx)
       A = np.diag(b) + np.diag(a[1:], -1) + np.diag(c[:-1], 1)
       F = np.diag([nu * SIG_F * v for v in vol])
       lam, vec = np.linalg.eig(np.linalg.solve(A, F))
       idx = np.argsort(-lam.real)
       return lam.real[idx][:nmodes], vec.real[:, idx][:, :nmodes]


   if __name__ == '__main__':
       geom, R, mat, nx = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4])
       nu = set_material(mat)
       k, phi, it = power(geom, R, nu, nx)
       ke, B = exact(geom, R, nu)
       print(f"{geom} R={R} mat={mat} cells={nx}: k_FV = {k:.8f}  k_exact(diffusion) = {ke:.8f}"
             f"  B = {B:.6f}  power its = {it}")

**Listing —** ``det/diff1d.f90``

::

   ! diff1d.f90 -- one-group diffusion k-eigenvalue, slab or sphere, finite volume
   ! Same discretisation, boundary condition and power iteration as diff1d.py.
   ! build: gfortran -O2 diff1d.f90 -o diff1d
   ! run  : ./diff1d sphere 7.428998 Ua 400
   program diff1d
     implicit none
     integer, parameter :: dp = kind(1.0d0)
     real(dp) :: SIG_T, SIG_F, SIG_C, SIG_S, SIG_A, D
     character(len=8) :: mat
     character(len=40) :: geom, arg
     real(dp) :: R, nu, h, t, g, k, kn, fo, fn, ke, Bk, lo, hi, mid
     real(dp), allocatable :: a(:), b(:), c(:), vol(:), area(:), phi(:), phin(:), src(:)
     integer :: nx, m, i, it

     call get_command_argument(1, geom)
     call get_command_argument(2, arg); read(arg,*) R
     call get_command_argument(3, mat)
     call set_material(mat, nu, SIG_F, SIG_C, SIG_S, SIG_T)
     SIG_A = SIG_F + SIG_C ; D = 1.0_dp/(3.0_dp*SIG_T)
     call get_command_argument(4, arg); read(arg,*) nx
     allocate(a(nx), b(nx), c(nx), vol(nx), area(0:nx), phi(nx), phin(nx), src(nx))
     m = 2 ; if (trim(geom) == 'slab') m = 0
     h = R/nx
     do i = 0, nx
        area(i) = (i*h)**m
     end do
     do i = 1, nx
        vol(i) = (((i)*h)**(m+1) - ((i-1)*h)**(m+1))/(m+1)
     end do
     a = 0 ; b = 0 ; c = 0
     do i = 1, nx
        b(i) = SIG_A*vol(i)
        if (i > 1)  then ; t = D*area(i-1)/h ; a(i) = -t ; b(i) = b(i) + t ; end if
        if (i < nx) then ; t = D*area(i)/h   ; c(i) = -t ; b(i) = b(i) + t ; end if
     end do
     g = (2.0_dp*D/h)*0.5_dp/(0.5_dp + 2.0_dp*D/h)
     b(nx) = b(nx) + g*area(nx)

     phi = 1.0_dp ; k = 1.0_dp
     do it = 1, 100000
        src = nu*SIG_F*phi*vol/k
        call thomas(nx, a, b, c, src, phin)
        fo = sum(nu*SIG_F*phi*vol) ; fn = sum(nu*SIG_F*phin*vol)
        kn = k*fn/fo
        if (abs(kn - k) < 1.0e-12_dp) then ; k = kn ; phi = phin ; exit ; end if
        k = kn ; phi = phin
     end do

     ! exact eigenvalue of the diffusion model by bisection
     lo = 1.0e-9_dp
     if (m == 0) then ; hi = acos(-1.0_dp)/(2*R) - 1.0e-12_dp
     else             ; hi = acos(-1.0_dp)/R - 1.0e-12_dp ; end if
     do i = 1, 200
        mid = 0.5_dp*(lo + hi)
        if (f(lo)*f(mid) <= 0.0_dp) then ; hi = mid ; else ; lo = mid ; end if
     end do
     Bk = 0.5_dp*(lo + hi) ; ke = nu*SIG_F/(SIG_A + D*Bk*Bk)
     write(*,'(a,a,f9.6,a,a,a,i0,a,f12.8,a,f12.8,a,f9.6,a,i0)') trim(geom), ' R=', R, &
          ' mat=', trim(mat), ' cells=', nx, ': k_FV = ', k, '  k_exact(diffusion) = ', ke, &
          '  B = ', Bk, '  power its = ', it
   contains
     subroutine set_material(name, nu, sf, sc, ss, st)
       ! Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)
       character(len=*), intent(in) :: name
       real(dp), intent(out) :: nu, sf, sc, ss, st
       st = 0.32640_dp
       select case (trim(name))
       case ('PUa') ; nu = 3.24_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp
       case ('PUb') ; nu = 2.84_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp
       case ('Ua')  ; nu = 2.70_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp
       case ('Ub')  ; nu = 2.797101_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp
       case default ; stop 'unknown material'
       end select
     end subroutine set_material

     real(dp) function f(x)
       real(dp), intent(in) :: x
       if (m == 0) then
          f = tan(x*R) - 1.0_dp/(2*D*x)
       else
          f = 1.0_dp - x*R/tan(x*R) - R/(2*D)
       end if
     end function f
     subroutine thomas(n, aa, bb, cc, dd, x)
       integer, intent(in) :: n
       real(dp), intent(in) :: aa(n), bb(n), cc(n), dd(n)
       real(dp), intent(out) :: x(n)
       real(dp) :: cp(n), dq(n), mm
       integer :: j
       cp(1) = cc(1)/bb(1) ; dq(1) = dd(1)/bb(1)
       do j = 2, n
          mm = bb(j) - aa(j)*cp(j-1)
          cp(j) = cc(j)/mm ; dq(j) = (dd(j) - aa(j)*dq(j-1))/mm
       end do
       x(n) = dq(n)
       do j = n - 1, 1, -1
          x(j) = dq(j) - cp(j)*x(j+1)
       end do
     end subroutine thomas
   end program diff1d

**Listing —** ``det/cp_slab.py``

::

   #!/usr/bin/env python3
   """cp_slab.py -- collision-probability (integral transport) k-eigenvalue, bare slab.
   (Illustrative solver for the survey section; Python only.)

   Integral form of the one-group equation with flat-flux regions i = 1..I:
      Sig_t V_j phi_j = sum_i P_ij V_i q_i ,     q_i = Sig_s phi_i + nu Sig_f phi_i / k
   P_ij = probability that a neutron born uniformly and isotropically in region i
   makes its next collision in region j.  Slab geometry, homogeneous medium,
   optical thicknesses tau_i (Lewis & Miller 1984, Sec. 5-3):
      P_ii = 1 - (1/tau_i) [ 1/2 - E3(tau_i) ]
      P_ij = (1/(2 tau_i)) [ E3(t) - E3(t+tau_i) - E3(t+tau_j) + E3(t+tau_i+tau_j) ] ,
             t = optical distance between the facing edges of i and j,
   E3 = exponential integral (DLMF 8.19).  Full slab -a..a, vacuum on both faces.

   usage: python3 cp_slab.py 2.872934 Ua 200
   """
   import sys
   import numpy as np
   from scipy.special import expn

   MATERIALS = {
       'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
       'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
   }


   def cp_matrix(I, tau):
       P = np.zeros((I, I))
       E3 = lambda x: expn(3, x)
       for i in range(I):
           P[i, i] = 1.0 - (0.5 - E3(tau)) / tau
           for j in range(I):
               if j != i:
                   t = (abs(i - j) - 1) * tau
                   P[i, j] = (E3(t) - 2 * E3(t + tau) + E3(t + 2 * tau)) / (2 * tau)
       return P


   def keff(a, mat, I):
       m = MATERIALS[mat]
       h = 2 * a / I
       tau = m['st'] * h
       P = cp_matrix(I, tau)
       # Sig_t phi_j = sum_i P_ij (Sig_s + nuSig_f/k) phi_i   (equal volumes)
       A = m['st'] * np.eye(I) - m['ss'] * P.T
       F = m['nu'] * m['sf'] * P.T
       lam, vec = np.linalg.eig(np.linalg.solve(A, F))
       j = np.argmax(lam.real)
       phi = np.abs(vec[:, j].real)
       escape = 1.0 - P.sum(axis=1)                     # first-flight escape probability
       return lam.real[j], phi / phi.max(), escape, sorted(lam.real, reverse=True)[:3]


   if __name__ == '__main__':
       a, mat, I = float(sys.argv[1]), sys.argv[2], int(sys.argv[3])
       k, phi, esc, top = keff(a, mat, I)
       print(f"CP slab a={a} {mat} regions={I}: k_eff = {k:.8f}   k1/k0 = {top[1]/top[0]:.5f}")

**Listing —** ``det/fd_hydrogen.py``

::

   #!/usr/bin/env python3
   """fd_hydrogen.py -- hydrogen radial eigenproblem by second-order finite differences.

   Atomic units.  u(r) = r R(r) satisfies (Griffiths 1995, Sec. 4.2)
      -1/2 u'' + [ l(l+1)/(2 r^2) - 1/r ] u = E u ,   u(0) = u(R_max) = 0.
   Grid r_i = i h (i = 1..N), h = R_max/(N+1).  3-point Laplacian ->
   symmetric tridiagonal matrix  H_ii = 1/h^2 + V_eff(r_i),  H_i,i+1 = -1/(2h^2).
   Eigenvalues -> E_n ; eigenvectors -> u_n(r_i), normalised  h * sum u^2 = 1.

   Exact:  E_n = -1/(2 n^2),
           R_nl = sqrt((2/n)^3 (n-l-1)!/(2n (n+l)!)) e^{-r/n} (2r/n)^l L^{(2l+1)}_{n-l-1}(2r/n)
           with generalised Laguerre polynomials (DLMF 18.5.12 / recurrence 18.9.13).

   usage: python3 fd_hydrogen.py 0 60 2000      (l, R_max, N)
   """
   import math
   import sys
   import numpy as np
   from scipy.linalg import eigh_tridiagonal


   def laguerre(n, alpha, x):
       """Generalised Laguerre L_n^(alpha)(x) by the three-term recurrence (DLMF 18.9.13)."""
       if n == 0:
           return np.ones_like(x)
       l0, l1 = np.ones_like(x), 1.0 + alpha - x
       for k in range(1, n):
           l0, l1 = l1, ((2 * k + alpha + 1 - x) * l1 - (k + alpha) * l0) / (k + 1)
       return l1


   def u_exact(n, l, r):
       norm = math.sqrt((2.0 / n) ** 3 * math.factorial(n - l - 1) / (2 * n * math.factorial(n + l)))
       rho = 2.0 * r / n
       return r * norm * np.exp(-r / n) * rho ** l * laguerre(n - l - 1, 2 * l + 1, rho)


   def solve(l, Rmax, N, nev=4):
       h = Rmax / (N + 1)
       r = h * np.arange(1, N + 1)
       d = 1.0 / h ** 2 + l * (l + 1) / (2 * r ** 2) - 1.0 / r
       e = -0.5 / h ** 2 * np.ones(N - 1)
       E, U = eigh_tridiagonal(d, e, select='i', select_range=(0, nev - 1))
       U = U / np.sqrt(h)                                   # h * sum u^2 = 1
       for j in range(nev):                                 # sign convention: u > 0 near origin
           if U[np.argmax(np.abs(U[: max(3, N // 50), j])), j] < 0:
               U[:, j] *= -1
       return r, h, E, U


   if __name__ == '__main__':
       l, Rmax, N = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
       r, h, E, U = solve(l, Rmax, N)
       print(f"l={l} R_max={Rmax} N={N} h={h:.5f}")
       for j, Ej in enumerate(E):
           n = j + l + 1
           ue = u_exact(n, l, r)
           print(f"n={n}: E_FD = {Ej:.8f}  exact = {-0.5 / n**2:.8f}  err = {Ej + 0.5 / n**2:.3e}"
                 f"  norm = {h * np.sum(U[:, j]**2):.10f}  ||u-u_ex||_2 = {math.sqrt(h * np.sum((U[:, j] - ue)**2)):.3e}")
       O = h * U.T @ U
       print(f"max |<u_i|u_j>| (i != j) = {np.max(np.abs(O - np.diag(np.diag(O)))):.3e}")

**Listing —** ``det/fd_hydrogen.f90``

::

   ! fd_hydrogen.f90 -- hydrogen radial eigenproblem by second-order finite differences
   ! Same matrix as fd_hydrogen.py.  Eigenvalues by Sturm-sequence bisection,
   ! eigenvectors by inverse iteration (no LAPACK needed).
   ! build: gfortran -O2 fd_hydrogen.f90 -o fd_hydrogen
   ! run  : ./fd_hydrogen 0 60 2000
   program fd_hydrogen
     implicit none
     integer, parameter :: dp = kind(1.0d0), NEV = 4
     character(len=40) :: arg
     real(dp), allocatable :: r(:), d(:), u(:,:), ue(:)
     real(dp) :: Rmax, h, eoff, E(NEV), lo, hi, mid, ov, maxov
     integer :: l, N, i, j, k, nq

     call get_command_argument(1, arg); read(arg,*) l
     call get_command_argument(2, arg); read(arg,*) Rmax
     call get_command_argument(3, arg); read(arg,*) N
     allocate(r(N), d(N), u(N,NEV), ue(N))
     h = Rmax/(N + 1)
     do i = 1, N
        r(i) = i*h
        d(i) = 1.0_dp/h**2 + l*(l+1)/(2.0_dp*r(i)**2) - 1.0_dp/r(i)
     end do
     eoff = -0.5_dp/h**2

     do j = 1, NEV                       ! j-th smallest eigenvalue by bisection
        lo = -1.0_dp ; hi = 1.0_dp
        do k = 1, 200
           mid = 0.5_dp*(lo + hi)
           if (count_below(mid) >= j) then ; hi = mid ; else ; lo = mid ; end if
        end do
        E(j) = 0.5_dp*(lo + hi)
        call inverse_iteration(E(j) + 1.0e-10_dp, u(:,j))
     end do

     write(*,'(a,i0,a,f6.1,a,i0,a,f8.5)') 'l=', l, ' R_max=', Rmax, ' N=', N, ' h=', h
     do j = 1, NEV
        nq = j + l
        call u_exact(nq, l, ue)
        if (sum(u(1:max(3,N/50),j)) < 0.0_dp) u(:,j) = -u(:,j)
        write(*,'(a,i0,a,f12.8,a,f12.8,a,es10.3,a,f13.10,a,es10.3)') 'n=', nq, ': E_FD = ', E(j), &
             '  exact = ', -0.5_dp/nq**2, '  err = ', E(j) + 0.5_dp/nq**2, '  norm = ', &
             h*sum(u(:,j)**2), '  ||u-u_ex||_2 = ', sqrt(h*sum((u(:,j) - ue)**2))
     end do
     maxov = 0.0_dp
     do i = 1, NEV
        do j = i + 1, NEV
           ov = h*sum(u(:,i)*u(:,j)) ; maxov = max(maxov, abs(ov))
        end do
     end do
     write(*,'(a,es10.3)') 'max |<u_i|u_j>| (i != j) = ', maxov
   contains
     integer function count_below(x)      ! Sturm count: # eigenvalues < x
       real(dp), intent(in) :: x
       real(dp) :: q
       integer :: m
       count_below = 0 ; q = d(1) - x
       if (q < 0.0_dp) count_below = 1
       do m = 2, N
          if (q == 0.0_dp) q = 1.0e-300_dp
          q = (d(m) - x) - eoff*eoff/q
          if (q < 0.0_dp) count_below = count_below + 1
       end do
     end function count_below

     subroutine inverse_iteration(shift, v)
       real(dp), intent(in) :: shift
       real(dp), intent(out) :: v(N)
       real(dp) :: cp(N), dq(N), m, b1
       integer :: it, i2
       v = 1.0_dp
       do it = 1, 5                       ! solve (H - shift) w = v by Thomas
          b1 = d(1) - shift
          cp(1) = eoff/b1 ; dq(1) = v(1)/b1
          do i2 = 2, N
             m = (d(i2) - shift) - eoff*cp(i2-1)
             cp(i2) = eoff/m ; dq(i2) = (v(i2) - eoff*dq(i2-1))/m
          end do
          v(N) = dq(N)
          do i2 = N - 1, 1, -1
             v(i2) = dq(i2) - cp(i2)*v(i2+1)
          end do
          v = v/sqrt(h*sum(v*v))
       end do
     end subroutine inverse_iteration

     subroutine u_exact(nn, ll, out)       ! u = r R_nl, Laguerre by DLMF 18.9.13
       integer, intent(in) :: nn, ll
       real(dp), intent(out) :: out(N)
       real(dp) :: alpha, norm, rho, l0, l1, l2
       integer :: i3, kk, p
       alpha = 2*ll + 1 ; p = nn - ll - 1
       norm = sqrt((2.0_dp/nn)**3*gamma(real(p+1,dp))/(2.0_dp*nn*gamma(real(nn+ll+1,dp))))
       do i3 = 1, N
          rho = 2.0_dp*r(i3)/nn
          l0 = 1.0_dp ; l1 = 1.0_dp + alpha - rho
          if (p == 0) then
             l1 = 1.0_dp
          else
             do kk = 1, p - 1
                l2 = ((2*kk + alpha + 1 - rho)*l1 - (kk + alpha)*l0)/(kk + 1)
                l0 = l1 ; l1 = l2
             end do
          end if
          out(i3) = r(i3)*norm*exp(-r(i3)/nn)*rho**ll*l1
       end do
     end subroutine u_exact
   end program fd_hydrogen

**Listing —** ``det/numerov_h.py``

::

   #!/usr/bin/env python3
   """numerov_h.py -- hydrogen radial equation by Numerov shooting (Appendix B).

   u'' = f(r) u ,  f(r) = l(l+1)/r^2 - 2/r - 2E   (atomic units)
   Numerov (local error O(h^6), global O(h^4)):
     u_{i+1} (1 - h^2 f_{i+1}/12) = 2 u_i (1 + 5 h^2 f_i/12) - u_{i-1} (1 - h^2 f_{i-1}/12)
   Outward integration from u_0 = 0, u_1 = h^{l+1}(1 - h/(l+1)), keeping the finite
   limit f(r)u(r) -> -2 (l = 0) at r = 0 in the first step; eigenvalue E_n found by bisection
   on the node count of u on [0, R_max]  (n - l - 1 nodes inside, sign of u(R_max)).

   usage: python3 numerov_h.py 0 60 6000
   """
   import sys


   def shoot(E, l, Rmax, N, start='series'):
       h = Rmax / N
       f = lambda r: l * (l + 1) / (r * r) - 2.0 / r - 2.0 * E
       u0 = 0.0
       u1 = h ** (l + 1) * (1.0 - h / (l + 1))     # series start u = r^{l+1}(1 - r/(l+1) + ...)
       g0 = -2.0 if l == 0 else 0.0                  # lim_{r->0} f(r) u(r)  (Coulomb singularity)
       if start == 'naive':                          # pitfall demo: ignore the singular limit
           u1, g0 = h ** (l + 1), 0.0
       f1 = f(h)
       nodes = 0
       for i in range(1, N):
           r2 = (i + 1) * h
           f2 = f(r2)
           f0 = f(i * h - h) if i > 1 else 0.0
           if i == 1:
               u2 = (2 * u1 * (1 + 5 * h * h * f1 / 12) + h * h * g0 / 12) / (1 - h * h * f2 / 12)
           else:
               u2 = (2 * u1 * (1 + 5 * h * h * f1 / 12) - u0 * (1 - h * h * f0 / 12)) / (1 - h * h * f2 / 12)
           if u2 * u1 < 0:
               nodes += 1
           u0, u1, f1 = u1, u2, f2
           if abs(u1) > 1e250:                # rescale to avoid overflow
               u0, u1 = u0 * 1e-250, u1 * 1e-250
       return nodes


   def eigen(n, l, Rmax, N, start='series'):
       lo, hi = -1.0, -1e-6
       target = n - l - 1                     # bound state with n-l-1 interior nodes
       for _ in range(100):
           mid = 0.5 * (lo + hi)
           if shoot(mid, l, Rmax, N, start) > target:
               hi = mid
           else:
               lo = mid
       return 0.5 * (lo + hi)


   if __name__ == '__main__':
       l, Rmax, N = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
       for n in range(l + 1, l + 4):
           E = eigen(n, l, Rmax, N)
           print(f"n={n} l={l}: E_Numerov = {E:.10f}  exact = {-0.5 / n**2:.10f}  err = {E + 0.5 / n**2:.3e}")

**Listing —** ``det/numerov_h.f90``

::

   ! numerov_h.f90 -- hydrogen radial equation by Numerov shooting (Appendix B)
   ! Same algorithm as numerov_h.py (node-count bisection on E).
   ! build: gfortran -O2 numerov_h.f90 -o numerov_h
   ! run  : ./numerov_h 0 60 6000
   program numerov_h
     implicit none
     integer, parameter :: dp = kind(1.0d0)
     character(len=40) :: arg
     real(dp) :: Rmax, lo, hi, mid, E
     integer :: l, N, nq, k
     call get_command_argument(1, arg); read(arg,*) l
     call get_command_argument(2, arg); read(arg,*) Rmax
     call get_command_argument(3, arg); read(arg,*) N
     do nq = l + 1, l + 3
        lo = -1.0_dp ; hi = -1.0e-6_dp
        do k = 1, 100
           mid = 0.5_dp*(lo + hi)
           if (shoot(mid) > nq - l - 1) then ; hi = mid ; else ; lo = mid ; end if
        end do
        E = 0.5_dp*(lo + hi)
        write(*,'(a,i0,a,i0,a,f14.10,a,f14.10,a,es10.3)') 'n=', nq, ' l=', l, &
             ': E_Numerov = ', E, '  exact = ', -0.5_dp/nq**2, '  err = ', E + 0.5_dp/nq**2
     end do
   contains
     real(dp) function f(r, En)
       real(dp), intent(in) :: r, En
       f = l*(l+1)/(r*r) - 2.0_dp/r - 2.0_dp*En
     end function f
     integer function shoot(En)
       real(dp), intent(in) :: En
       real(dp) :: h, u0, u1, u2, f0, f1, f2, g0
       integer :: i
       h = Rmax/N ; u0 = 0.0_dp ; u1 = h**(l+1)*(1.0_dp - h/(l+1))   ! series start
       g0 = 0.0_dp ; if (l == 0) g0 = -2.0_dp      ! lim f*u at r = 0
       f1 = f(h, En) ; shoot = 0
       do i = 1, N - 1
          f2 = f((i+1)*h, En)
          if (i == 1) then
             u2 = (2*u1*(1 + 5*h*h*f1/12) + h*h*g0/12)/(1 - h*h*f2/12)
          else
             f0 = f((i-1)*h, En)
             u2 = (2*u1*(1 + 5*h*h*f1/12) - u0*(1 - h*h*f0/12))/(1 - h*h*f2/12)
          end if
          if (u2*u1 < 0.0_dp) shoot = shoot + 1
          u0 = u1 ; u1 = u2 ; f1 = f2
          if (abs(u1) > 1.0e250_dp) then ; u0 = u0*1.0e-250_dp ; u1 = u1*1.0e-250_dp ; end if
       end do
     end function shoot
   end program numerov_h

C.3 Recurrences, resonance, iterations and convergence (Chapters 3–6)
---------------------------------------------------------------------

**Listing —** ``rec/rec_demo.py``

::

   #!/usr/bin/env python3
   """rec_demo.py -- recurrence relations in Monte Carlo and deterministic transport (Chapter 3).

   modes
     legendre x t lmax   : forward recurrence (l+1)P_{l+1} = (2l+1) x P_l - l P_{l-1}   (DLMF 18.9.1),
                           verified against the generating function (1-2xt+t^2)^{-1/2} (DLMF 18.12.11)
     expint   x nmax     : E_{n+1}(x) = (e^{-x} - x E_n(x))/n   (DLMF 8.19.12) run FORWARD from E_1
                           and BACKWARD from E_nmax; shows which direction is stable
     skip     k          : LCG skip-ahead  x_{n+k} = g^k x_n mod 2^48 by binary powering,
                           checked against k single steps
     neumann  T c N R    : transmission of a normally incident beam through a slab, split by the
                           number of collisions n: Monte Carlo tally T_n versus the deterministic
                           collision-probability (Neumann-series) recurrence f_{n+1} = c P^T f_n
   usage: python3 rec_demo.py neumann 2.0 0.9 200000 200
   """
   import math
   import sys
   sys.path.insert(0, '/home/claude/lec/code/mc')
   from rng import LCG48, G, M24, M48


   # ------------------------------------------------------------------ Legendre
   def legendre_forward(x, lmax):
       P = [1.0, x]
       for l in range(1, lmax):
           P.append(((2 * l + 1) * x * P[l] - l * P[l - 1]) / (l + 1))
       return P


   # ------------------------------------------------------------------ exponential integrals
   def expint_E1(x):
       """E_1(x): power series for x <= 1, continued fraction (modified Lentz) otherwise."""
       if x <= 1.0:
           s, term, k = 0.0, 1.0, 0
           while True:
               k += 1
               term *= -x / k
               d = -term / k
               s += d
               if abs(d) < 1e-17 * abs(s):
                   break
           return -0.5772156649015329 - math.log(x) + s
       b = x + 1.0
       c = 1e300
       d = 1.0 / b
       h = d
       for i in range(1, 500):
           an = -i * i
           b += 2.0
           d = 1.0 / (an * d + b)
           c = b + an / c
           de = c * d
           h *= de
           if abs(de - 1.0) < 1e-16:
               break
       return h * math.exp(-x)


   def expint_forward(x, nmax):
       E = [0.0, expint_E1(x)]
       for n in range(1, nmax):
           E.append((math.exp(-x) - x * E[n]) / n)
       return E          # E[n] = E_n(x), n = 1..nmax


   def expint_backward(x, nmax, start):
       """Backward recurrence E_n = (e^{-x} - n E_{n+1})/x from a given E_nmax."""
       E = [0.0] * (nmax + 1)
       E[nmax] = start
       for n in range(nmax - 1, 0, -1):
           E[n] = (math.exp(-x) - n * E[n + 1]) / x
       return E


   # ------------------------------------------------------------------ LCG skip-ahead
   def mulmod48(a, b):
       """(a*b) mod 2^48 with 24-bit splitting: identical to the Fortran version."""
       a_hi, a_lo = a >> 24, a & 0xFFFFFF
       b_hi, b_lo = b >> 24, b & 0xFFFFFF
       mid = (a_hi * b_lo + a_lo * b_hi) % M24
       return (a_lo * b_lo + mid * M24) % M48


   def skip_ahead(x, k):
       """x_{n+k} = g^k x_n mod 2^48, g^k by square-and-multiply: O(log k) operations."""
       gk, base = 1, G
       while k > 0:
           if k & 1:
               gk = mulmod48(gk, base)
           base = mulmod48(base, base)
           k >>= 1
       return mulmod48(gk, x)


   # ------------------------------------------------------------------ Neumann series
   def E3(x):
       E = expint_forward(x, 3) if x > 0 else None
       return 0.5 if x == 0 else E[3]


   def cp_neumann(T, c, R, nmax):
       """Deterministic: T_n by the collision-probability recurrence (Sigma_t = 1)."""
       h = T / R
       # first-collision density of the uncollided beam in each region
       f = [math.exp(-i * h) - math.exp(-(i + 1) * h) for i in range(R)]
       Pii = 1.0 - (0.5 - E3(h)) / h
       Pij = {}
       for d in range(1, R):
           t = (d - 1) * h
           Pij[d] = (E3(t) - 2 * E3(t + h) + E3(t + 2 * h)) / (2 * h)
       # probability that a neutron born uniformly/isotropically in region i escapes through x = T
       PR = [(E3((R - 1 - i) * h) - E3((R - i) * h)) / (2 * h) for i in range(R)]
       Tn = [math.exp(-T)]
       for n in range(1, nmax + 1):
           e = [c * fi for fi in f]                       # emission after the n-th collision
           Tn.append(sum(ei * PR[i] for i, ei in enumerate(e)))
           f = [e[j] * Pii + sum(e[i] * Pij[abs(i - j)] for i in range(R) if i != j) for j in range(R)]
       return Tn


   def mc_neumann(T, c, N, nmax, seed=13579):
       """Monte Carlo: tally transmission according to the number of collisions suffered."""
       r = LCG48(seed)
       Tn = [0.0] * (nmax + 1)
       for _ in range(N):
           x, mu, n = 0.0, 1.0, 0
           while True:
               x += -math.log(r.next()) * mu
               if x >= T:
                   if n <= nmax:
                       Tn[n] += 1.0
                   break
               if x <= 0.0:
                   break
               if r.next() >= c:
                   break
               n += 1
               mu = 2.0 * r.next() - 1.0
       return [v / N for v in Tn]


   if __name__ == '__main__':
       mode = sys.argv[1]
       if mode == 'legendre':
           x, t, lmax = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
           P = legendre_forward(x, lmax)
           s = sum(P[l] * t ** l for l in range(lmax + 1))
           exact = 1.0 / math.sqrt(1 - 2 * x * t + t * t)
           print(f"x={x} t={t} lmax={lmax}: sum P_l t^l = {s:.15f}  generating fn = {exact:.15f}  "
                 f"diff = {s - exact:.2e}   P_{lmax}({x}) = {P[lmax]:.15e}")
       elif mode == 'expint':
           x, nmax = float(sys.argv[2]), int(sys.argv[3])
           Ef = expint_forward(x, nmax)
           Eb = expint_backward(x, nmax, Ef[nmax] * (1 + 1e-10))     # start perturbed by 1e-10
           print(f"x = {x}:  n   E_n forward            E_n backward (start error 1e-10)   rel. diff")
           for n in (1, 2, 3, 5, 10, 15, 20, 25, 30):
               if n <= nmax:
                   print(f"      {n:3d}  {Ef[n]:.15e}  {Eb[n]: .15e}  {abs(Eb[n] - Ef[n]) / Ef[n]:.2e}")
       elif mode == 'skip':
           k = int(sys.argv[2])
           x0 = 19073486328125
           xs = x0
           for _ in range(k):
               xs = mulmod48(G, xs)
           print(f"k={k}: stepping -> {xs}   skip-ahead -> {skip_ahead(x0, k)}   "
                 f"jump 10^12 -> {skip_ahead(x0, 10**12)}")
       elif mode == 'neumann':
           T, c, N, R = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
           nmax = 10
           Td = cp_neumann(T, c, R, nmax)
           Tm = mc_neumann(T, c, N, nmax)
           print(f"T={T} c={c}: n   T_n (Monte Carlo)   +/-        T_n (CP recurrence, {R} regions)")
           for n in range(nmax + 1):
               sd = math.sqrt(Tm[n] * (1 - Tm[n]) / N)
               print(f"           {n:2d}  {Tm[n]:.6f}      {sd:.6f}   {Td[n]:.6f}")
           print(f"     sum   {sum(Tm):.6f}                 {sum(Td):.6f}")

**Listing —** ``rec/rec_demo.f90``

::

   ! rec_demo.f90 -- recurrence relations in Monte Carlo and deterministic transport (Chapter 3)
   ! Same four modes and algorithms as rec_demo.py (legendre, expint, skip, neumann).
   ! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 rec_demo.f90 -o rec_demo
   ! run  : ./rec_demo neumann 2.0 0.9 200000 200
   program rec_demo
     use rng_mod
     implicit none
     character(len=40) :: mode, arg
     real(dp) :: x, t, s, ex, Tsl, c, sd
     real(dp), allocatable :: P(:), Ef(:), Eb(:), Tm(:), Td(:)
     integer :: lmax, nmax, l, n, i, Nh, R
     integer(i8) :: k, xs, kk
     integer, parameter :: show(9) = (/1, 2, 3, 5, 10, 15, 20, 25, 30/)

     call get_command_argument(1, mode)
     select case (trim(mode))
     case ('legendre')
        call get_command_argument(2, arg); read(arg,*) x
        call get_command_argument(3, arg); read(arg,*) t
        call get_command_argument(4, arg); read(arg,*) lmax
        allocate(P(0:lmax))
        P(0) = 1.0_dp ; P(1) = x
        do l = 1, lmax - 1                          ! DLMF 18.9.1
           P(l+1) = ((2*l + 1)*x*P(l) - l*P(l-1))/(l + 1)
        end do
        s = 0.0_dp
        do l = 0, lmax
           s = s + P(l)*t**l
        end do
        ex = 1.0_dp/sqrt(1.0_dp - 2.0_dp*x*t + t*t)  ! generating function, DLMF 18.12.11
        write(*,'(a,f4.2,a,f4.2,a,i0,a,f18.15,a,f18.15,a,es9.2,a,i0,a,es22.15)') 'x=', x, ' t=', t, &
             ' lmax=', lmax, ': sum P_l t^l = ', s, '  generating fn = ', ex, '  diff = ', s - ex, &
             '   P_', lmax, ' = ', P(lmax)
     case ('expint')
        call get_command_argument(2, arg); read(arg,*) x
        call get_command_argument(3, arg); read(arg,*) nmax
        allocate(Ef(nmax), Eb(nmax))
        call expint_forward(x, nmax, Ef)
        Eb(nmax) = Ef(nmax)*(1.0_dp + 1.0e-10_dp)   ! start perturbed by 1e-10
        do n = nmax - 1, 1, -1
           Eb(n) = (exp(-x) - n*Eb(n+1))/x
        end do
        write(*,'(a,f5.1,a)') 'x = ', x, &
             ':  n   E_n forward            E_n backward (start error 1e-10)   rel. diff'
        do i = 1, 9
           n = show(i)
           if (n <= nmax) write(*,'(6x,i3,2x,es22.15,2x,es23.15,2x,es9.2)') n, Ef(n), Eb(n), &
                abs(Eb(n) - Ef(n))/Ef(n)
        end do
     case ('skip')
        call get_command_argument(2, arg); read(arg,*) k
        xs = 19073486328125_i8
        do kk = 1, k
           xs = mulmod48(G, xs)
        end do
        write(*,'(a,i0,a,i0,a,i0,a,i0)') 'k=', k, ': stepping -> ', xs, '   skip-ahead -> ', &
             skip_ahead(19073486328125_i8, k), '   jump 10^12 -> ', &
             skip_ahead(19073486328125_i8, 1000000000000_i8)
     case ('neumann')
        call get_command_argument(2, arg); read(arg,*) Tsl
        call get_command_argument(3, arg); read(arg,*) c
        call get_command_argument(4, arg); read(arg,*) Nh
        call get_command_argument(5, arg); read(arg,*) R
        nmax = 10
        allocate(Tm(0:nmax), Td(0:nmax))
        call cp_neumann(Tsl, c, R, nmax, Td)
        call mc_neumann(Tsl, c, Nh, nmax, Tm)
        write(*,'(a,f4.1,a,f4.2,a,i0,a)') 'T=', Tsl, ' c=', c, &
             ': n   T_n (Monte Carlo)   +/-        T_n (CP recurrence, ', R, ' regions)'
        do n = 0, nmax
           sd = sqrt(Tm(n)*(1.0_dp - Tm(n))/Nh)
           write(*,'(11x,i2,2x,f8.6,6x,f8.6,3x,f8.6)') n, Tm(n), sd, Td(n)
        end do
        write(*,'(a,f8.6,17x,f8.6)') '     sum   ', sum(Tm), sum(Td)
     end select
   contains
     function mulmod48(a, b) result(p)               ! (a*b) mod 2^48, 24-bit split
       integer(i8), intent(in) :: a, b
       integer(i8) :: p, a_hi, a_lo, b_hi, b_lo, mid
       a_hi = a/M24 ; a_lo = mod(a, M24) ; b_hi = b/M24 ; b_lo = mod(b, M24)
       mid = mod(a_hi*b_lo + a_lo*b_hi, M24)
       p = mod(a_lo*b_lo + mid*M24, M48)
     end function mulmod48

     function skip_ahead(x0, kin) result(xk)         ! g^k by square-and-multiply
       integer(i8), intent(in) :: x0, kin
       integer(i8) :: xk, gk, base, kq
       gk = 1_i8 ; base = G ; kq = kin
       do while (kq > 0)
          if (mod(kq, 2_i8) == 1) gk = mulmod48(gk, base)
          base = mulmod48(base, base)
          kq = kq/2
       end do
       xk = mulmod48(gk, x0)
     end function skip_ahead

     real(dp) function expint_E1(z)                  ! series (z<=1) / continued fraction
       real(dp), intent(in) :: z
       real(dp) :: ssum, term, dd, b, cc, d, h, an, de
       integer :: j
       if (z <= 1.0_dp) then
          ssum = 0.0_dp ; term = 1.0_dp ; j = 0
          do
             j = j + 1
             term = -term*z/j
             dd = -term/j
             ssum = ssum + dd
             if (abs(dd) < 1.0e-17_dp*abs(ssum)) exit
          end do
          expint_E1 = -0.5772156649015329_dp - log(z) + ssum
       else
          b = z + 1.0_dp ; cc = 1.0e300_dp ; d = 1.0_dp/b ; h = d
          do j = 1, 499
             an = -real(j*j, dp)
             b = b + 2.0_dp
             d = 1.0_dp/(an*d + b)
             cc = b + an/cc
             de = cc*d
             h = h*de
             if (abs(de - 1.0_dp) < 1.0e-16_dp) exit
          end do
          expint_E1 = h*exp(-z)
       end if
     end function expint_E1

     subroutine expint_forward(z, nm, E)             ! DLMF 8.19.12, forward
       real(dp), intent(in) :: z
       integer, intent(in) :: nm
       real(dp), intent(out) :: E(nm)
       integer :: j
       E(1) = expint_E1(z)
       do j = 1, nm - 1
          E(j+1) = (exp(-z) - z*E(j))/j
       end do
     end subroutine expint_forward

     real(dp) function E3(z)
       real(dp), intent(in) :: z
       real(dp) :: E(3)
       if (z == 0.0_dp) then
          E3 = 0.5_dp
       else
          call expint_forward(z, 3, E) ; E3 = E(3)
       end if
     end function E3

     subroutine cp_neumann(TT, cs, RR, nm, Tn)
       real(dp), intent(in) :: TT, cs
       integer, intent(in) :: RR, nm
       real(dp), intent(out) :: Tn(0:nm)
       real(dp) :: h, f(RR), e(RR), PR(RR), Pd(0:RR-1), tt0
       integer :: ii, jj, nn, dd
       h = TT/RR
       do ii = 1, RR
          f(ii) = exp(-(ii-1)*h) - exp(-ii*h)
          PR(ii) = (E3((RR - ii)*h) - E3((RR - ii + 1)*h))/(2.0_dp*h)
       end do
       Pd(0) = 1.0_dp - (0.5_dp - E3(h))/h
       do dd = 1, RR - 1
          tt0 = (dd - 1)*h
          Pd(dd) = (E3(tt0) - 2.0_dp*E3(tt0 + h) + E3(tt0 + 2.0_dp*h))/(2.0_dp*h)
       end do
       Tn(0) = exp(-TT)
       do nn = 1, nm
          e = cs*f
          Tn(nn) = sum(e*PR)
          do jj = 1, RR
             f(jj) = 0.0_dp
             do ii = 1, RR
                f(jj) = f(jj) + e(ii)*Pd(abs(ii - jj))
             end do
          end do
       end do
     end subroutine cp_neumann

     subroutine mc_neumann(TT, cs, NN, nm, Tn)
       real(dp), intent(in) :: TT, cs
       integer, intent(in) :: NN, nm
       real(dp), intent(out) :: Tn(0:nm)
       real(dp) :: xx, mu
       integer :: hh, nc
       call rng_seed(13579_i8)
       Tn = 0.0_dp
       do hh = 1, NN
          xx = 0.0_dp ; mu = 1.0_dp ; nc = 0
          do
             xx = xx - log(rng())*mu
             if (xx >= TT) then
                if (nc <= nm) Tn(nc) = Tn(nc) + 1.0_dp
                exit
             end if
             if (xx <= 0.0_dp) exit
             if (rng() >= cs) exit
             nc = nc + 1
             mu = 2.0_dp*rng() - 1.0_dp
          end do
       end do
       Tn = Tn/NN
     end subroutine mc_neumann
   end program rec_demo

**Listing —** ``res/resonance.py``

::

   #!/usr/bin/env python3
   """resonance.py -- resonance absorption in an infinite homogeneous H + U-238 mixture (Chapter 4).

   One single-level Breit-Wigner (SLBW) capture resonance of U-238 at E0 = 6.674 eV, Doppler
   broadened with the psi function (Duderstadt & Hamilton 1976, Ch. 8 Sec. II):
       sigma_g(E)   = sigma0 (Gamma_g/Gamma) sqrt(E0/E) psi(x, xi)
       sigma_n,r(E) = sigma0 (Gamma_n/Gamma) psi(x, xi)           (interference term neglected)
       psi(x, xi)   = xi/(2 sqrt(pi)) Int exp(-xi^2 (x-y)^2/4) / (1+y^2) dy,
       x = 2(E-E0)/Gamma,  xi = Gamma/Delta,  Delta = sqrt(4 E0 kT / A).
   Moderator: hydrogen (alpha = 0), dilution sigma_d = N_H sigma_H / N_U barns per U atom.
   Source: 1 neutron at E_s = 50 eV; "escaped" = slowed below E_c = 4 eV.

   Three ways to obtain the resonance escape probability p:
     mc   : analog Monte Carlo slowing down (collision by collision)
     det  : deterministic solution of the slowing-down integral equation on a fine energy grid,
            marched downwards in energy (a recurrence: each F_i uses only higher energies)
     nr/wr: narrow-resonance and wide-resonance (infinite-mass) approximations
   usage: python3 resonance.py 100 300 200000      (sigma_d [b], T [K], MC histories)
   """
   import math
   import sys
   import numpy as np
   sys.path.insert(0, '/home/claude/lec/code/mc')
   from rng import LCG48

   # ---- resonance data (U-238, 6.67 eV)  [VERIFY against an evaluated file, e.g. ENDF/B-VIII.0]
   E0, GN, GG, A, SIGP = 6.674, 1.476e-3, 23.0e-3, 238.0508, 10.6
   GAM = GN + GG
   SIG0 = 2.6056e6 * ((A + 1) / A) ** 2 * (GN / GAM) / E0       # peak total resonance xs, barns
   KB = 8.617333e-5
   ES, EC, NE = 50.0, 4.0, 25001
   ALPHA = ((A - 1) / (A + 1)) ** 2


   def psi(x, xi):
       """Doppler-broadened line shape; xi = inf (T = 0) -> Lorentzian."""
       if xi is None:
           return 1.0 / (1.0 + x * x)
       if abs(x) > 200.0:
           return 1.0 / (1.0 + x * x)
       W = 12.0 / xi
       y = np.linspace(x - W, x + W, 4001)
       f = np.exp(-xi * xi * (x - y) ** 2 / 4.0) / (1.0 + y * y)
       return xi / (2.0 * math.sqrt(math.pi)) * float(np.sum((f[1:] + f[:-1]) * 0.5) * (y[1] - y[0]))


   def xs_table(T):
       """Cross-section table on a logarithmic energy grid E_i = ES exp(-i du), i = 0..NE-1."""
       du = math.log(ES / EC) / (NE - 1)
       E = ES * np.exp(-du * np.arange(NE))
       xi = None if T == 0 else GAM / math.sqrt(4.0 * E0 * KB * T / A)
       ps = np.array([psi(2.0 * (e - E0) / GAM, xi) for e in E])
       sg = SIG0 * (GG / GAM) * np.sqrt(E0 / E) * ps
       sn = SIG0 * (GN / GAM) * ps
       return E, du, sg, sn


   def interp(tab, E, du):
       t = math.log(ES / E) / du
       i = min(int(t), NE - 2)
       f = t - i
       return tab[i] + f * (tab[i + 1] - tab[i])


   def p_mc(sd, T, N, seed=97531, tab=None):
       E_, du, sg, sn = tab if tab is not None else xs_table(T)
       sgl, snl = sg.tolist(), sn.tolist()
       r = LCG48(seed)
       esc = 0
       for _ in range(N):
           E = ES
           while True:
               g = interp(sgl, E, du)
               su = SIGP + interp(snl, E, du)
               st = g + su + sd
               xi1 = r.next()
               if xi1 < g / st:
                   break                                   # captured in the resonance
               if xi1 < (g + su) / st:
                   E *= ALPHA + (1.0 - ALPHA) * r.next()   # elastic scatter on U-238
               else:
                   E *= r.next()                           # elastic scatter on hydrogen
               if E < EC:
                   esc += 1
                   break
       p = esc / N
       return p, math.sqrt(p * (1 - p) / N)


   def p_det(sd, T, tab=None):
       """March F(E) (collision density per unit energy) down the grid with the trapezoid rule."""
       E, du, sg, sn = tab if tab is not None else xs_table(T)
       su = SIGP + sn
       st = sg + su + sd
       cH, cU, cg = sd / st, su / st, sg / st
       gH = np.zeros(NE); gU = np.zeros(NE); F = np.zeros(NE)
       CH = np.zeros(NE); CU = np.zeros(NE)              # cumulative integrals from ES downward
       shift = math.log(1.0 / ALPHA) / du                # index offset of E/alpha
       A_abs = cg[0]                                     # first collision at ES captured
       for i in range(1, NE):
           w = E[i - 1] - E[i]
           # source: first collisions at ES scatter into [0, ES) (H) or [alpha ES, ES) (U)
           S1 = cH[0] / ES + (cU[0] / ((1 - ALPHA) * ES) if E[i] >= ALPHA * ES else 0.0)
           accH = CH[i - 1] + 0.5 * w * gH[i - 1]
           top = i - shift                                # fractional index of E_i/alpha
           if top <= 0:
               CUtop = 0.0
           else:
               j = int(top); f = top - j
               CUtop = CU[j] + f * (CU[j + 1] - CU[j]) if j + 1 < i else CU[j]
           accU = CU[i - 1] + 0.5 * w * gU[i - 1] - CUtop
           denom = 1.0 - 0.5 * w * (cH[i] + cU[i] / (1 - ALPHA)) / E[i]
           F[i] = (S1 + accH + accU / (1 - ALPHA)) / denom
           gH[i] = cH[i] * F[i] / E[i]
           gU[i] = cU[i] * F[i] / E[i]
           CH[i] = CH[i - 1] + 0.5 * w * (gH[i - 1] + gH[i])
           CU[i] = CU[i - 1] + 0.5 * w * (gU[i - 1] + gU[i])
       a = cg * F
       A_abs += float(np.sum(0.5 * (a[1:] + a[:-1]) * (E[:-1] - E[1:])))
       return 1.0 - A_abs, E, F


   def p_nr_wr(sd, T, tab=None):
       E, du, sg, sn = tab if tab is not None else xs_table(T)
       sb = sd + SIGP
       xiU = 1.0 + ALPHA * math.log(ALPHA) / (1.0 - ALPHA)
       fnr = sg * sb / (sg + sn + sb)
       fwr = sg * sd / (sg + sd)
       I_nr = float(np.sum(0.5 * (fnr[1:] + fnr[:-1])) * du)      # Int ... dE/E = Int ... du
       I_wr = float(np.sum(0.5 * (fwr[1:] + fwr[:-1])) * du)
       return math.exp(-I_nr / (sd + xiU * SIGP)), math.exp(-I_wr / sd), I_nr, I_wr


   if __name__ == '__main__':
       sd, T, N = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
       tab = xs_table(T)
       pm, sm = p_mc(sd, T, N, tab=tab)
       pd, _, _ = p_det(sd, T, tab=tab)
       pnr, pwr, Inr, Iwr = p_nr_wr(sd, T, tab=tab)
       print(f"sigma_d={sd:g} b T={T:g} K  sigma0={SIG0:.0f} b: p_MC = {pm:.5f} +/- {sm:.5f}   "
             f"p_det = {pd:.5f}   p_NR = {pnr:.5f}   p_WR = {pwr:.5f}   I_NR = {Inr:.3f} b")

**Listing —** ``res/resonance.f90``

::

   ! resonance.f90 -- resonance absorption in an infinite H + U-238 mixture (Chapter 4)
   ! Same model and algorithms as resonance.py: SLBW resonance at 6.674 eV with psi-function
   ! Doppler broadening; Monte Carlo slowing down; deterministic marching solution of the
   ! slowing-down equation; NR and WR approximations.
   ! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 resonance.f90 -o resonance
   ! run  : ./resonance 100 300 200000      (sigma_d [b], T [K], MC histories)
   program resonance
     use rng_mod
     implicit none
     real(dp), parameter :: E0 = 6.674_dp, GN = 1.476e-3_dp, GG = 23.0e-3_dp, A = 238.0508_dp
     real(dp), parameter :: SIGP = 10.6_dp, KB = 8.617333e-5_dp, ES = 50.0_dp, EC = 4.0_dp
     real(dp), parameter :: PI = 3.141592653589793_dp
     integer, parameter :: NE = 25001
     real(dp) :: GAM, SIG0, ALPHA, du, sd, T, xi, pm, sm, pdet, pnr, pwr, Inr, Iwr
     real(dp) :: E(NE), sg(NE), sn(NE)
     character(len=40) :: arg
     integer :: N, i

     call get_command_argument(1, arg); read(arg,*) sd
     call get_command_argument(2, arg); read(arg,*) T
     call get_command_argument(3, arg); read(arg,*) N
     GAM = GN + GG
     SIG0 = 2.6056e6_dp*((A + 1)/A)**2*(GN/GAM)/E0
     ALPHA = ((A - 1)/(A + 1))**2
     du = log(ES/EC)/(NE - 1)
     xi = -1.0_dp
     if (T > 0.0_dp) xi = GAM/sqrt(4.0_dp*E0*KB*T/A)
     do i = 1, NE                                   ! cross-section table
        E(i) = ES*exp(-du*(i - 1))
        sg(i) = SIG0*(GG/GAM)*sqrt(E0/E(i))*psi(2.0_dp*(E(i) - E0)/GAM, xi)
        sn(i) = SIG0*(GN/GAM)*psi(2.0_dp*(E(i) - E0)/GAM, xi)
     end do
     call p_mc(pm, sm)
     call p_det(pdet)
     call p_nr_wr(pnr, pwr, Inr, Iwr)
     write(*,'(a,f6.0,a,f6.0,a,f7.0,a,f8.5,a,f8.5,a,f8.5,a,f8.5,a,f8.5,a,f7.3,a)') 'sigma_d=', sd, &
          ' b T=', T, ' K  sigma0=', SIG0, ' b: p_MC = ', pm, ' +/- ', sm, '   p_det = ', pdet, &
          '   p_NR = ', pnr, '   p_WR = ', pwr, '   I_NR = ', Inr, ' b'
   contains
     real(dp) function psi(x, xq)                   ! Doppler line shape (trapezoid, 4001 points)
       real(dp), intent(in) :: x, xq
       real(dp) :: W, y, dy, f, s
       integer :: k
       if (xq < 0.0_dp .or. abs(x) > 200.0_dp) then
          psi = 1.0_dp/(1.0_dp + x*x) ; return
       end if
       W = 12.0_dp/xq ; dy = 2.0_dp*W/4000.0_dp ; s = 0.0_dp
       do k = 0, 4000
          y = x - W + k*dy
          f = exp(-xq*xq*(x - y)**2/4.0_dp)/(1.0_dp + y*y)
          if (k == 0 .or. k == 4000) f = 0.5_dp*f
          s = s + f
       end do
       psi = xq/(2.0_dp*sqrt(PI))*s*dy
     end function psi

     real(dp) function interp(tab, En)
       real(dp), intent(in) :: tab(NE), En
       real(dp) :: tq, f
       integer :: j
       tq = log(ES/En)/du ; j = min(int(tq), NE - 2) ; f = tq - j
       interp = tab(j+1) + f*(tab(j+2) - tab(j+1))
     end function interp

     subroutine p_mc(p, s)
       real(dp), intent(out) :: p, s
       real(dp) :: En, g, su, st, x1
       integer :: h, esc
       call rng_seed(97531_i8)
       esc = 0
       do h = 1, N
          En = ES
          do
             g = interp(sg, En) ; su = SIGP + interp(sn, En) ; st = g + su + sd
             x1 = rng()
             if (x1 < g/st) exit                          ! captured
             if (x1 < (g + su)/st) then
                En = En*(ALPHA + (1.0_dp - ALPHA)*rng())  ! U-238 elastic
             else
                En = En*rng()                             ! hydrogen elastic
             end if
             if (En < EC) then ; esc = esc + 1 ; exit ; end if
          end do
       end do
       p = real(esc, dp)/N ; s = sqrt(p*(1.0_dp - p)/N)
     end subroutine p_mc

     subroutine p_det(p)
       real(dp), intent(out) :: p
       real(dp) :: su(NE), st(NE), cH(NE), cU(NE), cg(NE), gH(NE), gU(NE), F(NE), CHc(NE), CUc(NE)
       real(dp) :: w, S1, accH, accU, top, ff, CUtop, denom, Aabs, shift, a1, a2
       integer :: j, jj
       su = SIGP + sn ; st = sg + su + sd
       cH = sd/st ; cU = su/st ; cg = sg/st
       gH = 0 ; gU = 0 ; F = 0 ; CHc = 0 ; CUc = 0
       shift = log(1.0_dp/ALPHA)/du
       Aabs = cg(1)
       do j = 2, NE                                   ! march downwards in energy
          w = E(j-1) - E(j)
          S1 = cH(1)/ES
          if (E(j) >= ALPHA*ES) S1 = S1 + cU(1)/((1.0_dp - ALPHA)*ES)
          accH = CHc(j-1) + 0.5_dp*w*gH(j-1)
          top = (j - 1) - shift                       ! 0-based fractional index of E_j/alpha
          if (top <= 0.0_dp) then
             CUtop = 0.0_dp
          else
             jj = int(top) ; ff = top - jj
             if (jj + 1 < j - 1) then
                CUtop = CUc(jj+1) + ff*(CUc(jj+2) - CUc(jj+1))
             else
                CUtop = CUc(jj+1)
             end if
          end if
          accU = CUc(j-1) + 0.5_dp*w*gU(j-1) - CUtop
          denom = 1.0_dp - 0.5_dp*w*(cH(j) + cU(j)/(1.0_dp - ALPHA))/E(j)
          F(j) = (S1 + accH + accU/(1.0_dp - ALPHA))/denom
          gH(j) = cH(j)*F(j)/E(j) ; gU(j) = cU(j)*F(j)/E(j)
          CHc(j) = CHc(j-1) + 0.5_dp*w*(gH(j-1) + gH(j))
          CUc(j) = CUc(j-1) + 0.5_dp*w*(gU(j-1) + gU(j))
       end do
       do j = 2, NE
          a1 = cg(j-1)*F(j-1) ; a2 = cg(j)*F(j)
          Aabs = Aabs + 0.5_dp*(a1 + a2)*(E(j-1) - E(j))
       end do
       p = 1.0_dp - Aabs
     end subroutine p_det

     subroutine p_nr_wr(pn, pw, In, Iw)
       real(dp), intent(out) :: pn, pw, In, Iw
       real(dp) :: sb, xiU, fn(NE), fw(NE)
       sb = sd + SIGP
       xiU = 1.0_dp + ALPHA*log(ALPHA)/(1.0_dp - ALPHA)
       fn = sg*sb/(sg + sn + sb)
       fw = sg*sd/(sg + sd)
       In = sum(0.5_dp*(fn(2:) + fn(:NE-1)))*du
       Iw = sum(0.5_dp*(fw(2:) + fw(:NE-1)))*du
       pn = exp(-In/(sd + xiU*SIGP)) ; pw = exp(-Iw/sd)
     end subroutine p_nr_wr
   end program resonance

**Listing —** ``iter/iter_demo.py``

::

   #!/usr/bin/env python3
   """iter_demo.py -- iterative and recursive algorithms in both families (Chapter 5).

   modes
     wielandt a ke_off      : one-group diffusion k-eigenvalue of a thick Ua slab (half-thickness a,
                              400 cells): plain power iteration versus Wielandt-shifted iteration
                                 (A - F/k_e) phi^{n+1} = (1/k^n - 1/k_e) F phi^n ,  k_e = k^n + ke_off
     gmres L c N nx m       : S_N fixed-source slab (Sigma_t = 1, vacuum faces, uniform source):
                              source iteration versus restarted GMRES(m) on (I - K) phi = b,
                              K = transport sweep of the scattering source; counts sweeps
     autocorr alpha delta n : Metropolis chain of the hydrogen VMC (Chapter 1): normalised
                              autocorrelation, integrated autocorrelation time tau_int (Sokal window),
                              effective sample size and error
   usage: python3 iter_demo.py gmres 100 0.999 8 1000 20
   """
   import math
   import sys
   sys.path.insert(0, '/home/claude/lec/code/det')
   sys.path.insert(0, '/home/claude/lec/code/mc')
   import diff1d
   import sn_slab
   from rng import LCG48


   # ------------------------------------------------------------------ Wielandt shift
   def thomas(a, b, c, d):
       return sn_slab.thomas(a, b, c, d)


   def wielandt(a, ke_off, nx=400, tol=1e-10):
       diff1d.set_material('Ua')
       A_, B_, C_, vol, h = diff1d.build('slab', a, nx)
       nuSf = diff1d.NU * diff1d.SIG_F
       res = {}
       for mode in ('power', 'wielandt'):
           phi, k, it = [1.0] * nx, 1.0, 0
           hist = []
           while True:
               it += 1
               Fphi = [nuSf * phi[i] * vol[i] for i in range(nx)]
               if mode == 'power':
                   psi = thomas(A_, B_, C_, [f / k for f in Fphi])
                   kn = k * sum(nuSf * psi[i] * vol[i] for i in range(nx)) / sum(Fphi)
                   s = sum(psi)
                   phin = [v / s * nx for v in psi]
               else:
                   ke = k + ke_off
                   Bs = [B_[i] - nuSf * vol[i] / ke for i in range(nx)]     # A - F/k_e
                   psi = thomas(A_, Bs, C_, Fphi)
                   mu = sum(Fphi) / sum(nuSf * psi[i] * vol[i] for i in range(nx))   # = 1/k - 1/k_e
                   kn = 1.0 / (mu + 1.0 / ke)
                   s = sum(psi)
                   phin = [v / s * nx for v in psi]
               hist.append(abs(kn - k))
               dk = abs(kn - k)
               k, phi = kn, phin
               if dk < tol and it > 2:
                   break
           res[mode] = (k, it, hist)
       return res


   # ------------------------------------------------------------------ GMRES on the sweep operator
   def make_ops(L, c, N, nx):
       mu, w = sn_slab.gauss_legendre(N)
       dx = L / nx

       def sweep_iso(src):                       # phi = L^{-1} (src/2), vacuum faces
           q = [0.5 * s for s in src]
           phi, *_ = sn_slab.sweep(nx, dx, 1.0, q, mu, w, 'vacuum')
           return phi
       b = sweep_iso([1.0] * nx)
       K = lambda v: sweep_iso([c * x for x in v])
       return K, b


   def si_solve(K, b, tol=1e-8, maxit=200000):
       x = [0.0] * len(b)
       for it in range(1, maxit + 1):
           xn = [bi + ki for bi, ki in zip(b, K(x))]
           err = max(abs(p - q) for p, q in zip(xn, x))
           x = xn
           if err < tol * max(abs(v) for v in x):
               return x, it
       return x, maxit


   def gmres_solve(K, b, m=20, tol=1e-8, maxrestart=500):
       """Restarted GMRES(m) for (I - K) x = b with modified Gram-Schmidt and Givens rotations."""
       n = len(b)
       dot = lambda u, v: sum(p * q for p, q in zip(u, v))
       Aop = lambda v: [vi - ki for vi, ki in zip(v, K(v))]
       x = [0.0] * n
       bnorm = math.sqrt(dot(b, b))
       sweeps = 0
       for _ in range(maxrestart):
           r = [bi - ai for bi, ai in zip(b, Aop(x))]; sweeps += 1
           beta = math.sqrt(dot(r, r))
           if beta < tol * bnorm:
               return x, sweeps
           V = [[ri / beta for ri in r]]
           H = [[0.0] * m for _ in range(m + 1)]
           cs, sn, g = [0.0] * m, [0.0] * m, [beta] + [0.0] * m
           j_end = m
           for j in range(m):
               wv = Aop(V[j]); sweeps += 1
               for i in range(j + 1):
                   H[i][j] = dot(wv, V[i])
                   wv = [a - H[i][j] * vv for a, vv in zip(wv, V[i])]
               H[j + 1][j] = math.sqrt(dot(wv, wv))
               V.append([a / H[j + 1][j] for a in wv] if H[j + 1][j] > 0 else wv)
               for i in range(j):                                    # apply old rotations
                   t = cs[i] * H[i][j] + sn[i] * H[i + 1][j]
                   H[i + 1][j] = -sn[i] * H[i][j] + cs[i] * H[i + 1][j]
                   H[i][j] = t
               den = math.hypot(H[j][j], H[j + 1][j])
               cs[j], sn[j] = H[j][j] / den, H[j + 1][j] / den
               H[j][j] = den; H[j + 1][j] = 0.0
               g[j + 1] = -sn[j] * g[j]; g[j] = cs[j] * g[j]
               if abs(g[j + 1]) < tol * bnorm:
                   j_end = j + 1
                   break
           y = [0.0] * j_end
           for i in range(j_end - 1, -1, -1):
               y[i] = (g[i] - sum(H[i][k] * y[k] for k in range(i + 1, j_end))) / H[i][i]
           for i in range(j_end):
               x = [xi + y[i] * vi for xi, vi in zip(x, V[i])]
       return x, sweeps


   # ------------------------------------------------------------------ Markov-chain autocorrelation
   def autocorr(alpha, delta, n, seed=24680):
       r = LCG48(seed)
       x, y, z = 0.5, 0.5, 0.5
       rr = math.sqrt(x * x + y * y + z * z)
       s, acc = [], 0
       for step in range(n + 10000):
           xn, yn, zn = x + delta * (r.next() - 0.5), y + delta * (r.next() - 0.5), z + delta * (r.next() - 0.5)
           rn = math.sqrt(xn * xn + yn * yn + zn * zn)
           if r.next() < math.exp(-2.0 * alpha * (rn - rr)):
               x, y, z, rr = xn, yn, zn, rn
               acc += step >= 10000
           if step >= 10000:
               s.append(-0.5 * alpha * alpha + (alpha - 1.0) / rr)
       m = sum(s) / n
       d = [v - m for v in s]
       c0 = sum(v * v for v in d) / n
       tau, t, rho = 0.5, 1, []
       while True:                                   # Sokal's automatic window: stop at t >= 6 tau
           ct = sum(d[i] * d[i + t] for i in range(n - t)) / (n - t)
           rho.append(ct / c0)
           tau += ct / c0
           if t >= 6 * tau or t > n // 10:
               break
           t += 1
       neff = n / (2 * tau)
       return m, math.sqrt(c0 / n), math.sqrt(c0 / neff), tau, acc / n, rho


   if __name__ == '__main__':
       mode = sys.argv[1]
       if mode == 'wielandt':
           a, off = float(sys.argv[2]), float(sys.argv[3])
           res = wielandt(a, off)
           for k_, v in res.items():
               print(f"{k_:9s}: k = {v[0]:.10f}   iterations = {v[1]}")
       elif mode == 'gmres':
           L, c, N, nx, m = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
           K, b = make_ops(L, c, N, nx)
           xs, its = si_solve(K, b)
           xg, sw = gmres_solve(K, b, m)
           print(f"L={L} c={c} S{N} cells={nx}: SI sweeps = {its}   phi(mid) = {xs[nx // 2]:.6f}   |   "
                 f"GMRES({m}) sweeps = {sw}   phi(mid) = {xg[nx // 2]:.6f}")
       elif mode == 'autocorr':
           alpha, delta, n = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
           m, naive, err, tau, acc, _ = autocorr(alpha, delta, n)
           print(f"alpha={alpha} delta={delta} n={n}: E = {m:.6f}  naive err = {naive:.6f}  "
                 f"tau_int = {tau:.2f}  N_eff = {n / (2 * tau):.0f}  err = {err:.6f}  acceptance = {acc:.3f}")

**Listing —** ``iter/iter_demo.f90``

::

   ! iter_demo.f90 -- iterative and recursive algorithms (Chapter 5); same modes as iter_demo.py
   !   wielandt a ke_off       power iteration vs Wielandt shift, Ua slab diffusion (400 cells)
   !   gmres L c N nx m        S_N fixed source: source iteration vs restarted GMRES(m)
   !   autocorr alpha delta n  Metropolis chain: integrated autocorrelation time (Sokal window)
   ! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 iter_demo.f90 -o iter_demo
   program iter_demo
     use rng_mod
     implicit none
     real(dp), parameter :: PI = 3.141592653589793_dp
     character(len=40) :: mode, arg
     integer :: nq, nx, m, n
     real(dp) :: a, off, L, c, alpha, delta
     real(dp), allocatable :: mu(:), w(:)

     call get_command_argument(1, mode)
     select case (trim(mode))
     case ('wielandt')
        call get_command_argument(2, arg); read(arg,*) a
        call get_command_argument(3, arg); read(arg,*) off
        call run_wielandt(a, off, 400)
     case ('gmres')
        call get_command_argument(2, arg); read(arg,*) L
        call get_command_argument(3, arg); read(arg,*) c
        call get_command_argument(4, arg); read(arg,*) nq
        call get_command_argument(5, arg); read(arg,*) nx
        call get_command_argument(6, arg); read(arg,*) m
        allocate(mu(nq), w(nq))
        call gauss_legendre(nq, mu, w)
        call run_gmres()
     case ('autocorr')
        call get_command_argument(2, arg); read(arg,*) alpha
        call get_command_argument(3, arg); read(arg,*) delta
        call get_command_argument(4, arg); read(arg,*) n
        call run_autocorr()
     end select
   contains
     ! ======================================================== Wielandt
     subroutine run_wielandt(ah, ke_off, nc)
       real(dp), intent(in) :: ah, ke_off
       integer, intent(in) :: nc
       real(dp), parameter :: ST = 0.32640_dp, SF = 0.065280_dp, SCp = 0.013056_dp, NUv = 2.70_dp
       real(dp) :: D, SA, h, g, t, av(nc), bv(nc), cv(nc), bs(nc), vol(nc), area(0:nc)
       real(dp) :: phi(nc), psi(nc), Fphi(nc), k, kn, ke, muw, s
       integer :: i, it, imode
       D = 1.0_dp/(3.0_dp*ST) ; SA = SF + SCp ; h = ah/nc
       area = 1.0_dp
       vol = h
       av = 0 ; bv = 0 ; cv = 0
       do i = 1, nc
          bv(i) = SA*vol(i)
          if (i > 1)  then ; t = D*area(i-1)/h ; av(i) = -t ; bv(i) = bv(i) + t ; end if
          if (i < nc) then ; t = D*area(i)/h   ; cv(i) = -t ; bv(i) = bv(i) + t ; end if
       end do
       g = (2.0_dp*D/h)*0.5_dp/(0.5_dp + 2.0_dp*D/h)
       bv(nc) = bv(nc) + g*area(nc)
       do imode = 1, 2
          phi = 1.0_dp ; k = 1.0_dp ; it = 0
          do
             it = it + 1
             Fphi = NUv*SF*phi*vol
             if (imode == 1) then
                call thomas(nc, av, bv, cv, Fphi/k, psi)
                kn = k*sum(NUv*SF*psi*vol)/sum(Fphi)
             else
                ke = k + ke_off
                bs = bv - NUv*SF*vol/ke                ! A - F/k_e
                call thomas(nc, av, bs, cv, Fphi, psi)
                muw = sum(Fphi)/sum(NUv*SF*psi*vol)     ! = 1/k - 1/k_e
                kn = 1.0_dp/(muw + 1.0_dp/ke)
             end if
             s = sum(psi) ; phi = psi/s*nc
             if (abs(kn - k) < 1.0e-10_dp .and. it > 2) then ; k = kn ; exit ; end if
             k = kn
          end do
          if (imode == 1) then
             write(*,'(a,f14.10,a,i0)') 'power    : k = ', k, '   iterations = ', it
          else
             write(*,'(a,f14.10,a,i0)') 'wielandt : k = ', k, '   iterations = ', it
          end if
       end do
     end subroutine run_wielandt

     ! ======================================================== S_N operators and GMRES
     subroutine gauss_legendre(nn, x, wt)
       integer, intent(in) :: nn
       real(dp), intent(out) :: x(nn), wt(nn)
       real(dp) :: z, p0, p1, p2, dpn, dz, tm
       integer :: i, j, k2, it
       do i = 1, nn
          z = cos(PI*(i - 1 + 0.75_dp)/(nn + 0.5_dp))
          do it = 1, 100
             p0 = 1.0_dp ; p1 = z
             do k2 = 2, nn
                p2 = ((2*k2 - 1)*z*p1 - (k2 - 1)*p0)/k2 ; p0 = p1 ; p1 = p2
             end do
             dpn = nn*(z*p1 - p0)/(z*z - 1.0_dp) ; dz = p1/dpn ; z = z - dz
             if (abs(dz) < 1.0e-15_dp) exit
          end do
          x(i) = z ; wt(i) = 2.0_dp/((1.0_dp - z*z)*dpn*dpn)
       end do
       do i = 1, nn - 1
          do j = i + 1, nn
             if (x(j) < x(i)) then
                tm = x(i); x(i) = x(j); x(j) = tm ; tm = wt(i); wt(i) = wt(j); wt(j) = tm
             end if
          end do
       end do
     end subroutine gauss_legendre

     subroutine sweep_iso(src, phi)               ! phi = L^{-1}(src/2), vacuum faces, Sigma_t = 1
       real(dp), intent(in) :: src(:)
       real(dp), intent(out) :: phi(:)
       real(dp) :: dx, am, c2, pin, pc
       integer :: k2, i
       dx = L/nx ; phi = 0.0_dp
       do k2 = 1, nq
          am = abs(mu(k2)) ; c2 = 2.0_dp*am/dx ; pin = 0.0_dp
          if (mu(k2) < 0.0_dp) then
             do i = nx, 1, -1
                pc = (0.5_dp*src(i) + c2*pin)/(1.0_dp + c2)
                phi(i) = phi(i) + w(k2)*pc ; pin = 2.0_dp*pc - pin
             end do
          else
             do i = 1, nx
                pc = (0.5_dp*src(i) + c2*pin)/(1.0_dp + c2)
                phi(i) = phi(i) + w(k2)*pc ; pin = 2.0_dp*pc - pin
             end do
          end if
       end do
     end subroutine sweep_iso

     subroutine applyA(v, out)                    ! (I - K) v,  K v = sweep(c v)
       real(dp), intent(in) :: v(:)
       real(dp), intent(out) :: out(:)
       call sweep_iso(c*v, out)
       out = v - out
     end subroutine applyA

     subroutine run_gmres()
       real(dp) :: b(nx), xs(nx), xn(nx), kx(nx), xg(nx), r(nx), wv(nx)
       real(dp) :: V(nx, m+1), H(m+1, m), cs(m), sn(m), gv(m+1), y(m)
       real(dp) :: err, beta, bnorm, den, tq
       integer :: its, sweeps, i, j, jend, kk, restart
       call sweep_iso((/(1.0_dp, i = 1, nx)/), b)
       xs = 0.0_dp                                 ! ---- source iteration
       do its = 1, 200000
          call sweep_iso(c*xs, kx) ; xn = b + kx
          err = maxval(abs(xn - xs)) ; xs = xn
          if (err < 1.0e-8_dp*maxval(abs(xs))) exit
       end do
       xg = 0.0_dp ; sweeps = 0 ; bnorm = sqrt(sum(b*b))   ! ---- GMRES(m)
       do restart = 1, 500
          call applyA(xg, r) ; r = b - r ; sweeps = sweeps + 1
          beta = sqrt(sum(r*r))
          if (beta < 1.0e-8_dp*bnorm) exit
          V = 0 ; H = 0 ; gv = 0 ; gv(1) = beta ; V(:,1) = r/beta ; jend = m
          do j = 1, m
             call applyA(V(:,j), wv) ; sweeps = sweeps + 1
             do i = 1, j                           ! modified Gram-Schmidt
                H(i,j) = sum(wv*V(:,i)) ; wv = wv - H(i,j)*V(:,i)
             end do
             H(j+1,j) = sqrt(sum(wv*wv))
             if (H(j+1,j) > 0.0_dp) V(:,j+1) = wv/H(j+1,j)
             do i = 1, j - 1                       ! apply previous Givens rotations
                tq = cs(i)*H(i,j) + sn(i)*H(i+1,j)
                H(i+1,j) = -sn(i)*H(i,j) + cs(i)*H(i+1,j)
                H(i,j) = tq
             end do
             den = hypot(H(j,j), H(j+1,j))
             cs(j) = H(j,j)/den ; sn(j) = H(j+1,j)/den
             H(j,j) = den ; H(j+1,j) = 0.0_dp
             gv(j+1) = -sn(j)*gv(j) ; gv(j) = cs(j)*gv(j)
             if (abs(gv(j+1)) < 1.0e-8_dp*bnorm) then ; jend = j ; exit ; end if
          end do
          do i = jend, 1, -1                       ! back substitution
             y(i) = gv(i)
             do kk = i + 1, jend
                y(i) = y(i) - H(i,kk)*y(kk)
             end do
             y(i) = y(i)/H(i,i)
          end do
          do i = 1, jend
             xg = xg + y(i)*V(:,i)
          end do
       end do
       write(*,'(a,f6.1,a,f6.4,a,i0,a,i0,a,i0,a,f12.6,a,i0,a,i0,a,f12.6)') 'L=', L, ' c=', c, ' S', nq, &
            ' cells=', nx, ': SI sweeps = ', its, '   phi(mid) = ', xs(nx/2+1), '   |   GMRES(', m, &
            ') sweeps = ', sweeps, '   phi(mid) = ', xg(nx/2+1)
     end subroutine run_gmres

     subroutine thomas(nn, aa, bb, cc, dd, x)
       integer, intent(in) :: nn
       real(dp), intent(in) :: aa(nn), bb(nn), cc(nn), dd(nn)
       real(dp), intent(out) :: x(nn)
       real(dp) :: cp(nn), dq(nn), mm
       integer :: j
       cp(1) = cc(1)/bb(1) ; dq(1) = dd(1)/bb(1)
       do j = 2, nn
          mm = bb(j) - aa(j)*cp(j-1) ; cp(j) = cc(j)/mm ; dq(j) = (dd(j) - aa(j)*dq(j-1))/mm
       end do
       x(nn) = dq(nn)
       do j = nn - 1, 1, -1
          x(j) = dq(j) - cp(j)*x(j+1)
       end do
     end subroutine thomas

     ! ======================================================== Markov-chain autocorrelation
     subroutine run_autocorr()
       real(dp), allocatable :: s(:)
       real(dp) :: x, y, z, rr, xn, yn, zn, rn, mean, c0, ct, tau, neff
       integer :: step, acc, t, i, k3
       allocate(s(n))
       call rng_seed(24680_i8)
       x = 0.5_dp ; y = 0.5_dp ; z = 0.5_dp ; rr = sqrt(x*x + y*y + z*z) ; acc = 0 ; k3 = 0
       do step = 0, n + 10000 - 1
          xn = x + delta*(rng() - 0.5_dp) ; yn = y + delta*(rng() - 0.5_dp) ; zn = z + delta*(rng() - 0.5_dp)
          rn = sqrt(xn*xn + yn*yn + zn*zn)
          if (rng() < exp(-2.0_dp*alpha*(rn - rr))) then
             x = xn ; y = yn ; z = zn ; rr = rn
             if (step >= 10000) acc = acc + 1
          end if
          if (step >= 10000) then ; k3 = k3 + 1 ; s(k3) = -0.5_dp*alpha*alpha + (alpha - 1.0_dp)/rr ; end if
       end do
       mean = sum(s)/n ; s = s - mean ; c0 = sum(s*s)/n
       tau = 0.5_dp ; t = 1
       do                                         ! Sokal automatic window
          ct = 0.0_dp
          do i = 1, n - t
             ct = ct + s(i)*s(i+t)
          end do
          ct = ct/(n - t) ; tau = tau + ct/c0
          if (t >= 6.0_dp*tau .or. t > n/10) exit
          t = t + 1
       end do
       neff = n/(2.0_dp*tau)
       write(*,'(a,f4.2,a,f4.2,a,i0,a,f10.6,a,f9.6,a,f7.2,a,f7.0,a,f9.6,a,f6.3)') 'alpha=', alpha, &
            ' delta=', delta, ' n=', n, ': E = ', mean, '  naive err = ', sqrt(c0/n), '  tau_int = ', tau, &
            '  N_eff = ', neff, '  err = ', sqrt(c0/neff), '  acceptance = ', real(acc,dp)/n
     end subroutine run_autocorr
   end program iter_demo

**Listing —** ``conv/conv_demo.py``

::

   #!/usr/bin/env python3
   """conv_demo.py -- convergence theory in practice (Chapter 6).

   modes
     coverage T c N R ref mode : R independent Monte Carlo replicas of the slab transmission problem
                                 (N histories each; independent streams by LCG skip-ahead, Ch. 3).
                                 Fraction of replicas whose +/-1 sigma and +/-2 sigma intervals contain
                                 the reference value 'ref', mean relative error, mean variance of the
                                 variance (VOV), fraction of replicas with zero score.
     stability T mu            : Lax equivalence demonstration for the streaming operator
                                 mu dpsi/dx + psi = 0 on a slab of optical thickness T: exit flux by
                                 explicit Euler, implicit Euler (step), diamond difference, exact.
   usage: python3 conv_demo.py coverage 2.0 0.0 1000 1000 0.1353352832366127 analog
   """
   import math
   import sys
   sys.path.insert(0, '/home/claude/lec/code/mc')
   sys.path.insert(0, '/home/claude/lec/code/rec')
   from rng import LCG48
   from rec_demo import skip_ahead

   STRIDE = 10 ** 9           # random numbers reserved per replica


   def replica(T, c, N, mode, seed):
       r = LCG48()
       r.x = seed
       s1 = s2 = s4 = 0.0
       scores = []
       for _ in range(N):
           x, mu, w, tr = 0.0, 1.0, 1.0, 0.0
           while True:
               x += -math.log(r.next()) * mu
               if x >= T:
                   tr = w
                   break
               if x <= 0.0:
                   break
               if mode == 'analog':
                   if r.next() >= c:
                       break
               else:
                   w *= c
                   if w < 0.1:
                       if r.next() < w / 0.5:
                           w = 0.5
                       else:
                           break
               mu = 2.0 * r.next() - 1.0
           scores.append(tr)
       m = sum(scores) / N
       d2 = sum((s - m) ** 2 for s in scores)
       d4 = sum((s - m) ** 4 for s in scores)
       sd = math.sqrt(d2 / N / (N - 1))
       vov = d4 / d2 ** 2 - 1.0 / N if d2 > 0 else float('nan')
       return m, sd, vov


   def coverage(T, c, N, R, ref, mode):
       seed0 = 19073486328125
       in1 = in2 = zero = 0
       rel, vovs = [], []
       for k in range(R):
           m, sd, vov = replica(T, c, N, mode, skip_ahead(seed0, k * STRIDE))
           if sd == 0.0:
               zero += 1
           in1 += abs(m - ref) <= sd
           in2 += abs(m - ref) <= 2 * sd
           if m > 0:
               rel.append(sd / m)
           if vov == vov:
               vovs.append(vov)
       return in1 / R, in2 / R, (sum(rel) / len(rel) if rel else float('nan')), \
           (sum(vovs) / len(vovs) if vovs else float('nan')), zero / R


   def stability(T, mu):
       exact = math.exp(-T / mu)
       rows = []
       for nx in (1, 2, 4, 8, 16, 32, 64, 128, 256):
           tau = T / nx
           r = tau / mu
           rows.append((nx, tau, (1 - r) ** nx, (1 / (1 + r)) ** nx, ((1 - r / 2) / (1 + r / 2)) ** nx))
       return exact, rows


   if __name__ == '__main__':
       mode = sys.argv[1]
       if mode == 'coverage':
           T, c, N, R, ref, gm = (float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]),
                                  int(sys.argv[5]), float(sys.argv[6]), sys.argv[7])
           f1, f2, rel, vov, z = coverage(T, c, N, R, ref, gm)
           print(f"T={T} c={c} N={N} R={R} {gm}: P(|err|<1s) = {f1:.3f}  P(|err|<2s) = {f2:.3f}  "
                 f"mean rel.err = {rel:.4f}  mean VOV = {vov:.4f}  zero-score replicas = {z:.3f}")
       elif mode == 'stability':
           T, mu = float(sys.argv[2]), float(sys.argv[3])
           exact, rows = stability(T, mu)
           print(f"T={T} mu={mu}: exact exit flux = {exact:.6e}")
           print("   nx    tau      explicit Euler      implicit (step)     diamond difference")
           for nx, tau, ex, im, dd in rows:
               print(f"  {nx:4d}  {tau:7.4f}  {ex: .6e}  {im: .6e}  {dd: .6e}")

**Listing —** ``conv/conv_demo.f90``

::

   ! conv_demo.f90 -- convergence theory in practice (Chapter 6); same modes as conv_demo.py
   !   coverage T c N R ref analog|implicit   confidence-interval coverage, VOV, zero scores
   !   stability T mu                         explicit / implicit / diamond-difference streaming
   ! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 conv_demo.f90 -o conv_demo
   program conv_demo
     use rng_mod
     implicit none
     character(len=40) :: mode, arg, gm   ! long enough for 4.539992976248485e-05
     real(dp) :: Tsl, c, ref, mu, f1, f2, rel, vov, z
     integer :: N, R

     call get_command_argument(1, mode)
     if (trim(mode) == 'coverage') then
        call get_command_argument(2, arg); read(arg,*) Tsl
        call get_command_argument(3, arg); read(arg,*) c
        call get_command_argument(4, arg); read(arg,*) N
        call get_command_argument(5, arg); read(arg,*) R
        call get_command_argument(6, arg); read(arg,*) ref
        call get_command_argument(7, gm)
        call coverage(f1, f2, rel, vov, z)
        write(*,'(a,f4.1,a,f3.1,a,i0,a,i0,1x,a,a,f5.3,a,f5.3,a,f6.4,a,f6.4,a,f5.3)') 'T=', Tsl, ' c=', c, &
             ' N=', N, ' R=', R, trim(gm), ': P(|err|<1s) = ', f1, '  P(|err|<2s) = ', f2, &
             '  mean rel.err = ', rel, '  mean VOV = ', vov, '  zero-score replicas = ', z
     else
        call get_command_argument(2, arg); read(arg,*) Tsl
        call get_command_argument(3, arg); read(arg,*) mu
        call stability()
     end if
   contains
     function mulmod48(a, b) result(p)
       integer(i8), intent(in) :: a, b
       integer(i8) :: p, a_hi, a_lo, b_hi, b_lo, mid
       a_hi = a/M24 ; a_lo = mod(a, M24) ; b_hi = b/M24 ; b_lo = mod(b, M24)
       mid = mod(a_hi*b_lo + a_lo*b_hi, M24)
       p = mod(a_lo*b_lo + mid*M24, M48)
     end function mulmod48

     function skip_ahead(x0, kin) result(xk)        ! independent streams (Chapter 3)
       integer(i8), intent(in) :: x0, kin
       integer(i8) :: xk, gk, base, kq
       gk = 1_i8 ; base = G ; kq = kin
       do while (kq > 0)
          if (mod(kq, 2_i8) == 1) gk = mulmod48(gk, base)
          base = mulmod48(base, base) ; kq = kq/2
       end do
       xk = mulmod48(gk, x0)
     end function skip_ahead

     subroutine coverage(p1, p2, mrel, mvov, pz)
       real(dp), intent(out) :: p1, p2, mrel, mvov, pz
       real(dp) :: sc(N), x, mu_, w, tr, m, d2, d4, sd, vv
       integer :: k, h, in1, in2, nz, nrel, nvov
       in1 = 0 ; in2 = 0 ; nz = 0 ; nrel = 0 ; nvov = 0 ; mrel = 0 ; mvov = 0
       do k = 0, R - 1
          state = skip_ahead(19073486328125_i8, int(k, i8)*1000000000_i8)
          do h = 1, N
             x = 0.0_dp ; mu_ = 1.0_dp ; w = 1.0_dp ; tr = 0.0_dp
             do
                x = x - log(rng())*mu_
                if (x >= Tsl) then ; tr = w ; exit ; end if
                if (x <= 0.0_dp) exit
                if (trim(gm) == 'analog') then
                   if (rng() >= c) exit
                else
                   w = w*c
                   if (w < 0.1_dp) then
                      if (rng() < w/0.5_dp) then ; w = 0.5_dp ; else ; exit ; end if
                   end if
                end if
                mu_ = 2.0_dp*rng() - 1.0_dp
             end do
             sc(h) = tr
          end do
          m = sum(sc)/N ; d2 = sum((sc - m)**2) ; d4 = sum((sc - m)**4)
          sd = sqrt(d2/N/(N - 1))
          if (sd == 0.0_dp) nz = nz + 1
          if (abs(m - ref) <= sd) in1 = in1 + 1
          if (abs(m - ref) <= 2.0_dp*sd) in2 = in2 + 1
          if (m > 0.0_dp) then ; mrel = mrel + sd/m ; nrel = nrel + 1 ; end if
          if (d2 > 0.0_dp) then ; vv = d4/d2**2 - 1.0_dp/N ; mvov = mvov + vv ; nvov = nvov + 1 ; end if
       end do
       p1 = real(in1, dp)/R ; p2 = real(in2, dp)/R ; pz = real(nz, dp)/R
       if (nrel > 0) mrel = mrel/nrel
       if (nvov > 0) mvov = mvov/nvov
     end subroutine coverage

     subroutine stability()
       real(dp) :: tau, rr
       integer :: nx, j
       write(*,'(a,f4.1,a,f4.2,a,es13.6)') 'T=', Tsl, ' mu=', mu, ': exact exit flux = ', exp(-Tsl/mu)
       write(*,'(a)') '   nx    tau      explicit Euler      implicit (step)     diamond difference'
       nx = 1
       do j = 1, 9
          tau = Tsl/nx ; rr = tau/mu
          write(*,'(2x,i4,2x,f7.4,3(2x,es13.6))') nx, tau, (1.0_dp - rr)**nx, (1.0_dp/(1.0_dp + rr))**nx, &
               ((1.0_dp - rr/2)/(1.0_dp + rr/2))**nx
          nx = 2*nx
       end do
     end subroutine stability
   end program conv_demo

C.4 Production-code inputs (Chapter 7)
--------------------------------------

**Listing —** ``prod/scale/godiva_csas1_xsdrn.inp``

::

   =csas1
   Godiva 1-D spherical S_N (XSDRNPM) -- deterministic counterpart of godiva_csas6.inp
   ' -----------------------------------------------------------------------------
   '  Problem B, Chapter 3/4.  Multigroup (252-group ENDF/B-VII.1) discrete-ordinates
   '  k_eff of the same sphere: compare with KENO-VI to separate method error from
   '  data error.  UNTESTED here.  [VERIFY the READ MODEL block syntax against the
   '  XSDRNPM chapter of the SCALE manual for your version.]
   ' -----------------------------------------------------------------------------
   v7-252
   read composition
     u-234  1  0  4.9184-4  293  end
     u-235  1  0  4.4994-2  293  end
     u-238  1  0  2.4984-3  293  end
   end composition
   read celldata
     infhommedium 1  end           ' fast metal system: no resonance cell needed
   end celldata
   read model
     Godiva sphere
   read parm
     sn=16  icon=k  igm=252  ievt=1  ' S16 quadrature, k-eigenvalue calculation
     epsilon=1e-6  ptc=1e-6
   end parm
   read geom
     igeo=3  izm=1                 ' igeo=3: spherical geometry, 1 zone
     zoneids 1 end zone
     radius 0.0  8.7407 end radius
     zonenumbers 1 end zonenumbers
     intervals 100 end intervals   ' 100 spatial mesh intervals (refine to test convergence)
   end geom
   end model
   end

**Listing —** ``prod/scale/cf252_mavric.inp``

::

   =mavric
   Cf-252 point source in PE block with Pb shield; 15 He-3 point detectors
   ' -----------------------------------------------------------------------------
   '  Problem A, Chapter 3.  SCALE 6.2/6.3 MAVRIC = Denovo (3-D S_N adjoint) +
   '  CADIS importance map + Monaco (multigroup Monte Carlo).  This is itself a
   '  HYBRID deterministic/MC method (Chapter 4).  UNTESTED here: run by a licensed
   '  user.  [VERIFY keyword spellings against the MAVRIC/Monaco manual.]
   '  Results are per source neutron (strength = 1).
   ' -----------------------------------------------------------------------------
   v7-200n47g
   read composition
     polyethylene  1  den=0.95  1.0  293  end
     pb            2  den=11.35 1.0  293  end
     he-3          3  0  1.0014-4      293  end
     dryair        4  1.0              293  end
   end composition

   read geometry
   global unit 1
     cuboid 1   15  -15   15 -15   15 -15          ' PE block  (xmax xmin ymax ymin zmax zmin)
     cuboid 2   20   15   15 -15   15 -15          ' Pb shield
     sphere 11  2.0  origin x=25.0     y=0.0
     sphere 12  2.0  origin x=17.6777  y=17.6777
     sphere 13  2.0  origin x=0.0      y=25.0
     sphere 14  2.0  origin x=-17.6777 y=17.6777
     sphere 15  2.0  origin x=-25.0    y=0.0
     sphere 16  2.0  origin x=50.0     y=0.0
     sphere 17  2.0  origin x=35.3553  y=35.3553
     sphere 18  2.0  origin x=0.0      y=50.0
     sphere 19  2.0  origin x=-35.3553 y=35.3553
     sphere 20  2.0  origin x=-50.0    y=0.0
     sphere 21  2.0  origin x=100.0    y=0.0
     sphere 22  2.0  origin x=70.7107  y=70.7107
     sphere 23  2.0  origin x=0.0      y=100.0
     sphere 24  2.0  origin x=-70.7107 y=70.7107
     sphere 25  2.0  origin x=-100.0   y=0.0
     sphere 99  200.0
     media 1 1 1
     media 2 1 2
     media 3 1 11
     media 3 1 12
     media 3 1 13
     media 3 1 14
     media 3 1 15
     media 3 1 16
     media 3 1 17
     media 3 1 18
     media 3 1 19
     media 3 1 20
     media 3 1 21
     media 3 1 22
     media 3 1 23
     media 3 1 24
     media 3 1 25
     media 4 1 99 -1 -2 -11 -12 -13 -14 -15 -16 -17 -18 -19 -20 -21 -22 -23 -24 -25
   boundary 99
   end geometry

   read definitions
     location 1   position  25.0      0.0     0 end location
     location 2   position  17.6777  17.6777  0 end location
     location 3   position   0.0     25.0     0 end location
     location 4   position -17.6777  17.6777  0 end location
     location 5   position -25.0      0.0     0 end location
     location 6   position  50.0      0.0     0 end location
     location 7   position  35.3553  35.3553  0 end location
     location 8   position   0.0     50.0     0 end location
     location 9   position -35.3553  35.3553  0 end location
     location 10  position -50.0      0.0     0 end location
     location 11  position 100.0      0.0     0 end location
     location 12  position  70.7107  70.7107  0 end location
     location 13  position   0.0    100.0     0 end location
     location 14  position -70.7107  70.7107  0 end location
     location 15  position -100.0     0.0     0 end location
     response 1                       ' He-3 (n,p) reaction rate per He-3 atom
       nuclide=2003  reaction=103
     end response
     distribution 1                   ' Cf-252 Watt spectrum, a = 1.025 MeV, b = 2.926 /MeV
       special="wattSpectrum"
       parameters 1.025 2.926 end
     end distribution
     gridGeometry 1                   ' mesh for the Denovo adjoint calculation
       xLinear 44 -110 110
       yLinear 44 -110 110
       zLinear 12  -30  30
       xplanes -20 -15 15 20 end
       yplanes -15 15 end
     end gridGeometry
   end definitions

   read sources
     src 1
       neutron  strength=1.0
       sphere 0.0                     ' point source at the origin
       eDistributionID=1
     end src
   end sources

   read tallies
     pointDetector 1  neutron locationID=1  responseID=1 end pointDetector
     pointDetector 2  neutron locationID=2  responseID=1 end pointDetector
     pointDetector 3  neutron locationID=3  responseID=1 end pointDetector
     pointDetector 4  neutron locationID=4  responseID=1 end pointDetector
     pointDetector 5  neutron locationID=5  responseID=1 end pointDetector
     pointDetector 6  neutron locationID=6  responseID=1 end pointDetector
     pointDetector 7  neutron locationID=7  responseID=1 end pointDetector
     pointDetector 8  neutron locationID=8  responseID=1 end pointDetector
     pointDetector 9  neutron locationID=9  responseID=1 end pointDetector
     pointDetector 10 neutron locationID=10 responseID=1 end pointDetector
     pointDetector 11 neutron locationID=11 responseID=1 end pointDetector
     pointDetector 12 neutron locationID=12 responseID=1 end pointDetector
     pointDetector 13 neutron locationID=13 responseID=1 end pointDetector
     pointDetector 14 neutron locationID=14 responseID=1 end pointDetector
     pointDetector 15 neutron locationID=15 responseID=1 end pointDetector
   end tallies

   read parameters
     randomSeed=00003acdd10e3f2e
     perBatch=100000  batches=100
   end parameters

   read importanceMap
     ' CADIS: adjoint source = response at the hardest-to-reach detector
     ' (behind the Pb shield, R = 100 cm, theta = 0 deg)
     adjointSource 1
       locationID=11  responseID=1
     end adjointSource
     gridGeometryID=1
     quadrature=8  legendre=3
   end importanceMap
   end data
   end

**Listing —** ``prod/geant4/CMakeLists.txt``

::

   # Geant4 application "nsrc": Problem A (Cf-252 + PE + Pb) and Problem B (Godiva)
   # UNTESTED in the authoring environment.  Requires Geant4 >= 11.0 built with
   # GEANT4_INSTALL_DATA=ON (G4NDL neutron data) .
   #   mkdir build && cd build && cmake .. && make -j
   #   ./nsrc runA.mac      ./nsrc runB.mac
   cmake_minimum_required(VERSION 3.16)
   project(nsrc CXX)
   find_package(Geant4 REQUIRED)
   include(${Geant4_USE_FILE})
   file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
   file(GLOB headers ${PROJECT_SOURCE_DIR}/include/*.hh)
   include_directories(${PROJECT_SOURCE_DIR}/include)
   add_executable(nsrc nsrc.cc ${sources} ${headers})
   target_link_libraries(nsrc ${Geant4_LIBRARIES})
   foreach(m runA.mac runB.mac)
     configure_file(${PROJECT_SOURCE_DIR}/${m} ${PROJECT_BINARY_DIR}/${m} COPYONLY)
   endforeach()

**Listing —** ``prod/geant4/nsrc.cc``

::

   // nsrc.cc -- main(): builds the run manager, physics list and user actions.
   // Physics: QGSP_BIC_HP = Binary-cascade hadronics + high-precision (G4NDL,
   // ENDF-based) neutron transport below 20 MeV; G4ThermalNeutrons adds the
   // S(alpha,beta) thermal-scattering models for materials whose element is a
   // "TS_" element (here TS_H_of_Polyethylene)  [VERIFY for your Geant4 version].
   #include "G4RunManagerFactory.hh"
   #include "G4UImanager.hh"
   #include "QGSP_BIC_HP.hh"
   #include "G4ThermalNeutrons.hh"
   #include "DetectorConstruction.hh"
   #include "Actions.hh"
   #include "Randomize.hh"

   int main(int argc, char** argv)
   {
     G4Random::setTheEngine(new CLHEP::MixMaxRng);
     auto* run = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);

     auto* det = new DetectorConstruction();          // geometry + materials (Problem A or B)
     run->SetUserInitialization(det);

     auto* phys = new QGSP_BIC_HP();                   // reference physics list
     phys->RegisterPhysics(new G4ThermalNeutrons());   // thermal S(alpha,beta) for TS_ materials
     run->SetUserInitialization(phys);

     run->SetUserInitialization(new ActionInitialization(det));  // source, scoring, output

     auto* ui = G4UImanager::GetUIpointer();
     if (argc > 1) ui->ApplyCommand(G4String("/control/execute ") + argv[1]);
     delete run;
     return 0;
   }

**Listing —** ``prod/geant4/include/DetectorConstruction.hh``

::

   // DetectorConstruction.hh -- geometry/materials for Problem A or B.
   #ifndef DetectorConstruction_h
   #define DetectorConstruction_h 1
   #include "G4VUserDetectorConstruction.hh"
   #include "G4ThreeVector.hh"
   #include "globals.hh"
   #include <vector>
   class G4LogicalVolume;
   class G4GenericMessenger;

   class DetectorConstruction : public G4VUserDetectorConstruction
   {
   public:
     DetectorConstruction();
     ~DetectorConstruction() override;
     G4VPhysicalVolume* Construct() override;

     const G4String& Problem() const { return fProblem; }        // "A" or "B"
     // detector bookkeeping shared with the scoring classes
     static constexpr int kNDet = 15;
     std::vector<G4LogicalVolume*> detLV;                        // one per detector
     std::vector<G4double> detR, detTheta;                       // cm, degrees
     G4double DetVolume() const;                                 // cm^3
     G4double FissileVolume() const;                             // Godiva only

   private:
     G4String fProblem = "A";
     G4GenericMessenger* fMessenger = nullptr;
   };
   #endif

**Listing —** ``prod/geant4/src/DetectorConstruction.cc``

::

   // DetectorConstruction.cc
   // Problem A: PE cube 30 cm (rho 0.95, H bound in polyethylene -> TS_H_of_Polyethylene),
   //            Pb slab 5 cm on the +x face, room air, 15 He-3 detector spheres.
   // Problem B: Godiva bare HEU sphere R = 8.7407 cm in vacuum, same 15 detectors.
   // Detector spheres: r = 2 cm, He-3 at 4 atm; centres at R = 25, 50, 100 cm and
   // theta = 0, 45, 90, 135, 180 deg (from +x, in the x-y plane).
   #include "DetectorConstruction.hh"
   #include "G4NistManager.hh"
   #include "G4Material.hh"
   #include "G4Element.hh"
   #include "G4Isotope.hh"
   #include "G4Box.hh"
   #include "G4Orb.hh"
   #include "G4LogicalVolume.hh"
   #include "G4PVPlacement.hh"
   #include "G4GenericMessenger.hh"
   #include "G4SystemOfUnits.hh"
   #include "G4PhysicalConstants.hh"

   DetectorConstruction::DetectorConstruction()
   {
     // UI command:  /nsrc/problem A|B   (must precede /run/initialize)
     fMessenger = new G4GenericMessenger(this, "/nsrc/", "problem selection");
     fMessenger->DeclareProperty("problem", fProblem, "A = Cf-252 shielded source, B = Godiva");
   }
   DetectorConstruction::~DetectorConstruction() { delete fMessenger; }

   G4double DetectorConstruction::DetVolume() const { return 4.0/3.0*pi*std::pow(2.0, 3); }
   G4double DetectorConstruction::FissileVolume() const { return 4.0/3.0*pi*std::pow(8.7407, 3); }

   G4VPhysicalVolume* DetectorConstruction::Construct()
   {
     auto* nist = G4NistManager::Instance();

     // ---- He-3 detector gas: 4 atm, 293.15 K -----------------------------------
     auto* iHe3 = new G4Isotope("He3", 2, 3, 3.0160293*g/mole);
     auto* elHe3 = new G4Element("Helium3", "He3", 1);
     elHe3->AddIsotope(iHe3, 1.0);
     const G4double pHe = 4.0*atmosphere, THe = 293.15*kelvin;
     const G4double rhoHe = pHe*(3.0160293*g/mole)/(k_Boltzmann*Avogadro*THe);
     auto* he3 = new G4Material("He3gas", rhoHe, 1, kStateGas, THe, pHe);
     he3->AddElement(elHe3, 1);

     // ---- world ------------------------------------------------------------------
     G4Material* worldMat = (fProblem == "A") ? nist->FindOrBuildMaterial("G4_AIR")
                                              : nist->FindOrBuildMaterial("G4_Galactic");
     auto* worldS = new G4Orb("World", 200*cm);
     auto* worldLV = new G4LogicalVolume(worldS, worldMat, "World");
     auto* worldPV = new G4PVPlacement(nullptr, {}, worldLV, "World", nullptr, false, 0, true);

     if (fProblem == "A") {
       // polyethylene with thermal-scattering hydrogen
       auto* elH_TS = new G4Element("TS_H_of_Polyethylene", "H_PE", 1.0, 1.0079*g/mole);
       auto* elC = nist->FindOrBuildElement("C");
       auto* pe = new G4Material("PE_TS", 0.95*g/cm3, 2, kStateSolid, 293.6*kelvin);
       pe->AddElement(elH_TS, 2);
       pe->AddElement(elC, 1);
       auto* pb = nist->FindOrBuildMaterial("G4_Pb");

       auto* blockLV = new G4LogicalVolume(new G4Box("PE", 15*cm, 15*cm, 15*cm), pe, "PE");
       new G4PVPlacement(nullptr, {}, blockLV, "PE", worldLV, false, 0, true);
       auto* shieldLV = new G4LogicalVolume(new G4Box("Pb", 2.5*cm, 15*cm, 15*cm), pb, "Pb");
       new G4PVPlacement(nullptr, G4ThreeVector(17.5*cm, 0, 0), shieldLV, "Pb", worldLV, false, 0, true);
     } else {
       // Godiva HEU metal: atom densities (atoms/b-cm) -> mass fractions
       const G4double N[3] = {4.9184e-4, 4.4994e-2, 2.4984e-3};       // U-234, U-235, U-238
       const G4double A[3] = {234.0409521, 235.0439299, 238.0507882};  // g/mol
       auto* elU = new G4Element("U_Godiva", "U", 3);
       elU->AddIsotope(new G4Isotope("U234", 92, 234, A[0]*g/mole), N[0]/(N[0]+N[1]+N[2]));
       elU->AddIsotope(new G4Isotope("U235", 92, 235, A[1]*g/mole), N[1]/(N[0]+N[1]+N[2]));
       elU->AddIsotope(new G4Isotope("U238", 92, 238, A[2]*g/mole), N[2]/(N[0]+N[1]+N[2]));
       G4double rho = 0;                                               // g/cm3 = sum N_i A_i / N_A * 1e24
       for (int i = 0; i < 3; ++i) rho += N[i]*1e24*A[i]/6.02214076e23;
       auto* heu = new G4Material("HEU_Godiva", rho*g/cm3, 1);
       heu->AddElement(elU, 1);
       auto* coreLV = new G4LogicalVolume(new G4Orb("Core", 8.7407*cm), heu, "Core");
       new G4PVPlacement(nullptr, {}, coreLV, "Core", worldLV, false, 0, true);
     }

     // ---- 15 detectors -------------------------------------------------------------
     const G4double radii[3] = {25., 50., 100.};
     const G4double thetas[5] = {0., 45., 90., 135., 180.};
     auto* detS = new G4Orb("Det", 2.0*cm);
     int id = 0;
     for (G4double R : radii)
       for (G4double th : thetas) {
         auto* lv = new G4LogicalVolume(detS, he3, "Det" + std::to_string(id));
         G4ThreeVector pos(R*std::cos(th*deg)*cm, R*std::sin(th*deg)*cm, 0);
         new G4PVPlacement(nullptr, pos, lv, "Det" + std::to_string(id), worldLV, false, id, true);
         detLV.push_back(lv); detR.push_back(R); detTheta.push_back(th);
         ++id;
       }
     return worldPV;
   }

**Listing —** ``prod/geant4/include/Actions.hh``

::

   // Actions.hh -- primary generator, run/stepping actions and the action initialization.
   #ifndef Actions_h
   #define Actions_h 1
   #include "G4VUserPrimaryGeneratorAction.hh"
   #include "G4VUserActionInitialization.hh"
   #include "G4UserRunAction.hh"
   #include "G4UserSteppingAction.hh"
   #include "G4Accumulable.hh"
   #include "globals.hh"
   #include <array>
   class G4ParticleGun;
   class DetectorConstruction;

   // Isotropic point source at the origin; energy sampled from a Watt spectrum
   //   f(E) ~ exp(-E/a) sinh(sqrt(b E)),  a = 1.025 MeV, b = 2.926 /MeV (Cf-252)
   //   For Godiva the same Watt form with U-235 thermal-fission parameters is used
   //   only as the *first-generation* source (a = 0.988 MeV, b = 2.249 /MeV) [VERIFY].
   class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction
   {
   public:
     explicit PrimaryGeneratorAction(const DetectorConstruction* det);
     ~PrimaryGeneratorAction() override;
     void GeneratePrimaries(G4Event*) override;
   private:
     G4double SampleWatt(G4double a, G4double b) const;   // Kalos-Whitlock style rejection
     G4ParticleGun* fGun;
     const DetectorConstruction* fDet;
   };

   // Scoring: track-length flux estimator in each detector,  phi = sum(step length)/V,
   // plus a count of He-3(n,p) reactions, plus (Godiva) neutrons born in fission.
   class RunAction : public G4UserRunAction
   {
   public:
     explicit RunAction(const DetectorConstruction* det);
     void BeginOfRunAction(const G4Run*) override;
     void EndOfRunAction(const G4Run*) override;
     void AddTrackLength(int i, G4double l) { fTL[i] += l; fTL2[i] += l*l; }
     void AddReaction(int i) { fNP[i] += 1.0; }
     void AddFissionNeutrons(int n) { fFissN += n; }
   private:
     const DetectorConstruction* fDet;
     std::array<G4double, 15> fTL{}, fTL2{}, fNP{};
     G4double fFissN = 0;
   };

   class SteppingAction : public G4UserSteppingAction
   {
   public:
     SteppingAction(const DetectorConstruction* det, RunAction* run) : fDet(det), fRun(run) {}
     void UserSteppingAction(const G4Step*) override;
   private:
     const DetectorConstruction* fDet;
     RunAction* fRun;
   };

   class ActionInitialization : public G4VUserActionInitialization
   {
   public:
     explicit ActionInitialization(const DetectorConstruction* det) : fDet(det) {}
     void Build() const override;
   private:
     const DetectorConstruction* fDet;
   };
   #endif

**Listing —** ``prod/geant4/src/Actions.cc``

::

   // Actions.cc -- source sampling, scoring and output.
   #include "Actions.hh"
   #include "DetectorConstruction.hh"
   #include "G4ParticleGun.hh"
   #include "G4Neutron.hh"
   #include "G4Event.hh"
   #include "G4Run.hh"
   #include "G4Step.hh"
   #include "G4Track.hh"
   #include "G4VProcess.hh"
   #include "G4LogicalVolume.hh"
   #include "G4SystemOfUnits.hh"
   #include "G4PhysicalConstants.hh"
   #include "Randomize.hh"
   #include <fstream>
   #include <cmath>

   // ------------------------------------------------------------------ source
   PrimaryGeneratorAction::PrimaryGeneratorAction(const DetectorConstruction* det) : fDet(det)
   {
     fGun = new G4ParticleGun(1);
     fGun->SetParticleDefinition(G4Neutron::Definition());
     fGun->SetParticlePosition(G4ThreeVector(0, 0, 0));
   }
   PrimaryGeneratorAction::~PrimaryGeneratorAction() { delete fGun; }

   // Watt sampling: draw E from the Maxwellian-like envelope g(E) ~ E^(1/2) exp(-E/a') is
   // avoided; we use the classic algorithm of the MCNP manual / Everett & Cashwell [VERIFY]:
   //   K = 1 + a b/8,  L = a (K + sqrt(K^2 - 1)),  M = L/a - 1
   //   repeat: x = -ln xi1, y = -ln xi2  until (y - M(x+1))^2 <= b L x ;  E = L x
   G4double PrimaryGeneratorAction::SampleWatt(G4double a, G4double b) const
   {
     const G4double K = 1.0 + a*b/8.0;
     const G4double L = a*(K + std::sqrt(K*K - 1.0));
     const G4double M = L/a - 1.0;
     while (true) {
       const G4double x = -std::log(G4UniformRand());
       const G4double y = -std::log(G4UniformRand());
       if ((y - M*(x + 1.0))*(y - M*(x + 1.0)) <= b*L*x) return L*x;   // MeV
     }
   }

   void PrimaryGeneratorAction::GeneratePrimaries(G4Event* ev)
   {
     const bool A = (fDet->Problem() == "A");
     const G4double E = A ? SampleWatt(1.025, 2.926) : SampleWatt(0.988, 2.249);
     // isotropic direction
     const G4double mu = 2.0*G4UniformRand() - 1.0, ph = twopi*G4UniformRand();
     const G4double st = std::sqrt(1.0 - mu*mu);
     fGun->SetParticleMomentumDirection(G4ThreeVector(st*std::cos(ph), st*std::sin(ph), mu));
     fGun->SetParticleEnergy(E*MeV);
     if (!A) {   // Godiva: start uniformly inside the sphere (r = R xi^(1/3))
       const G4double r = 8.7407*cm*std::cbrt(G4UniformRand());
       const G4double m2 = 2.0*G4UniformRand() - 1.0, p2 = twopi*G4UniformRand();
       const G4double s2 = std::sqrt(1.0 - m2*m2);
       fGun->SetParticlePosition(G4ThreeVector(r*s2*std::cos(p2), r*s2*std::sin(p2), r*m2));
     }
     fGun->GeneratePrimaryVertex(ev);
   }

   // ------------------------------------------------------------------ scoring
   RunAction::RunAction(const DetectorConstruction* det) : fDet(det) {}
   void RunAction::BeginOfRunAction(const G4Run*) { fTL.fill(0); fTL2.fill(0); fNP.fill(0); fFissN = 0; }

   void RunAction::EndOfRunAction(const G4Run* run)
   {
     const G4double N = run->GetNumberOfEvent();
     if (N == 0) return;
     const G4double V = fDet->DetVolume();                       // cm^3
     std::ofstream out("nsrc_problem" + fDet->Problem() + ".csv");
     out << "R_cm,theta_deg,flux_per_src_cm-2,rel_err_approx,He3np_per_src\n";
     for (int i = 0; i < 15; ++i) {
       const G4double phi = fTL[i]/cm/V/N;                       // track-length estimator
       // per-step variance (approximate: ignores correlation of steps within a history)
       const G4double m1 = fTL[i]/cm/N, m2 = fTL2[i]/(cm*cm)/N;
       const G4double rel = (m1 > 0) ? std::sqrt(std::max(0.0, m2 - m1*m1)/N)/m1 : 0.0;
       out << fDet->detR[i] << "," << fDet->detTheta[i] << "," << phi << "," << rel << ","
           << fNP[i]/N << "\n";
     }
     if (fDet->Problem() == "B")   // first-generation multiplication (NOT the fundamental-mode k)
       out << "# fission neutrons per source neutron (k_1 estimate) = " << fFissN/N << "\n";
     G4cout << "nsrc: results written for problem " << fDet->Problem() << G4endl;
   }

   void SteppingAction::UserSteppingAction(const G4Step* step)
   {
     const G4Track* tr = step->GetTrack();
     if (tr->GetDefinition() != G4Neutron::Definition()) {
       return;
     }
     auto* lv = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetLogicalVolume();
     for (int i = 0; i < 15; ++i)
       if (lv == fDet->detLV[i]) {
         fRun->AddTrackLength(i, step->GetStepLength());
         const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
         if (p && p->GetProcessName() == "neutronInelastic") fRun->AddReaction(i);  // He-3(n,p)
         break;
       }
     // Godiva: count secondary neutrons created by fission
     const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
     if (p && p->GetProcessName() == "nFission")
       for (const auto* sec : *step->GetSecondaryInCurrentStep())
         if (sec->GetDefinition() == G4Neutron::Definition()) fRun->AddFissionNeutrons(1);
   }

   void ActionInitialization::Build() const
   {
     auto* run = new RunAction(fDet);
     SetUserAction(new PrimaryGeneratorAction(fDet));
     SetUserAction(run);
     SetUserAction(new SteppingAction(fDet, run));
   }

**Listing —** ``prod/geant4/runA.mac``

::

   # runA.mac -- Problem A: Cf-252 in polyethylene with Pb shield
   /control/verbose 1
   /run/verbose 1
   /nsrc/problem A
   /run/initialize
   /random/setSeeds 12345 67890
   /run/beamOn 10000000

Bibliography
============

Numbers are used consistently in all chapters. **[VERIFY]** marks an
item or detail that could not be checked against a primary source while
preparing these notes.

[1] E. E. Lewis and W. F. Miller, Jr., *Computational Methods of Neutron
Transport*, Wiley-Interscience, New York, 1984, ISBN 0-471-09245-2;
reprinted by the American Nuclear Society, La Grange Park, IL, 1993,
ISBN 0-89448-452-4. Sections cited: 1-5, 1-6, 2-2, 2-4, 3-2, 3-3 (Eqs.
3-36 to 3-44), 3-5, 4-4, 4-6, 5-2, 5-3, 5-6, Ch. 6, 7-3, 7-4, 7-6, 7-7,
7-8.

[2] M. H. Kalos and P. A. Whitlock, *Monte Carlo Methods*, 2nd revised
and enlarged ed., Wiley-VCH, Weinheim, 2008, ISBN 978-3-527-40760-6.
Sections cited: 2.6–2.8, 3.1, 3.3, 3.5, 3.7, 6.1–6.5, 8.1, 9.3.2 (Eq.
9.22).

[3] J. J. Duderstadt and L. J. Hamilton, *Nuclear Reactor Analysis*,
Wiley, New York, 1976, ISBN 0-471-22363-8. Chapter 4 (Eq. 4-180),
Chapter 5 (§IV, Eq. 5-14, pp. 188–200).

[4] I. Lux and L. Koblinger, *Monte Carlo Particle Transport Methods:
Neutron and Photon Calculations*, CRC Press, Boca Raton, 1991, ISBN
0-8493-6074-9 (e-book ISBN 978-1-351-08328-7). Chapters 3 (direct
simulation), 6 (special games), 7 (optimisation of efficiency-increasing
techniques).

[5] D. J. Griffiths, *Introduction to Quantum Mechanics*, Prentice Hall,
Englewood Cliffs, NJ, 1995, ISBN 0-13-124405-1. Section 4.2, Eqs. 4.70,
4.86–4.88, 4.90, Table 4.5.

[6] N. Metropolis, A. W. Rosenbluth, M. N. Rosenbluth, A. H. Teller and
E. Teller, “Equation of State Calculations by Fast Computing Machines,”
*J. Chem. Phys.* 21 (1953) 1087–1092, DOI 10.1063/1.1699114.

[7] A. Sood, R. A. Forster and D. K. Parsons, “Analytical Benchmark Test
Set for Criticality Code Verification,” *Prog. Nucl. Energy* 42 (2003)
55–106, DOI 10.1016/S0149-1970(02)00098-7; also Los Alamos report
LA-13511 (1999). Problems 6, 8, 12, 14.

[8] M. L. Adams and E. W. Larsen, “Fast iterative methods for
discrete-ordinates particle transport calculations,” *Prog. Nucl.
Energy* 40 (2002) 3–159, DOI 10.1016/S0149-1970(01)00023-3.

[9] F. W. J. Olver et al. (eds.), *NIST Digital Library of Mathematical
Functions*, https://dlmf.nist.gov — Chapter 18
(https://dlmf.nist.gov/18): §§18.2, 18.3, 18.5.12, 18.9.1, 18.9.13,
18.12.11, 18.12.13; §8.19 (generalised exponential integral); §3.5
(Gauss quadrature).

[10] A. M. Voloschenko, “P1SA Scheme for Acceleration of Inner
Iterations Convergence Consistent with the Weighted Nodal Scheme for
Transport Equation in 1D Geometries,” *Proc. M&C 2011*, Rio de Janeiro,
Brazil, May 8–12, 2011, LAS/ANS, ISBN 978-85-63688-00-2.

[11] F. B. Brown, “On the Use of Shannon Entropy of the Fission
Distribution for Assessing Convergence of Monte Carlo Criticality
Calculations,” *PHYSOR-2006*, Vancouver, Canada, Sept. 10–14, 2006; Los
Alamos report LA-UR-06-3737.

[12] K. D. Lathrop, “Ray Effects in Discrete Ordinates Equations,”
*Nucl. Sci. Eng.* 32 (1968) 357–369, DOI 10.13182/NSE68-4.

[13] J. C. Wagner and A. Haghighat, “Automated Variance Reduction of
Monte Carlo Shielding Calculations Using the Discrete Ordinates Adjoint
Function,” *Nucl. Sci. Eng.* 128 (1998) 186–208, DOI 10.13182/NSE98-2.

[14] P. K. Romano, N. E. Horelik, B. R. Herman, A. G. Nelson, B. Forget
and K. Smith, “OpenMC: A state-of-the-art Monte Carlo code for research
and development,” *Ann. Nucl. Energy* 82 (2015) 90–97, DOI
10.1016/j.anucene.2014.07.048.

[15] S. Agostinelli et al. (Geant4 Collaboration), “Geant4 — a
simulation toolkit,” *Nucl. Instrum. Methods Phys. Res. A* 506 (2003)
250–303, DOI 10.1016/S0168-9002(03)01368-8.

[16] F. H. Fröhner, “Evaluation of ²⁵²Cf Prompt Fission Neutron Data
from 0 to 20 MeV by Watt Spectrum Fit,” *Nucl. Sci. Eng.* 106(3) (1990)
[VERIFY pages and DOI].

[17] *International Handbook of Evaluated Criticality Safety Benchmark
Experiments*, NEA/NSC/DOC(95)03, OECD Nuclear Energy Agency, evaluation
HEU-MET-FAST-001 (Godiva) [VERIFY edition, radius and atom densities].

[18] C. J. Werner (ed.), *MCNP Users Manual — Code Version 6.2*, Los
Alamos National Laboratory report LA-UR-17-29981, 2017 (Sec. 1.4,
execution line; output files OUTP, RUNTPE, MCTAL).

[19] W. A. Wieselquist and R. A. Lefebvre (eds.), *SCALE 6.3 User
Manual*, Oak Ridge National Laboratory, https://scale-manual.ornl.gov
(Ch. 1 Introduction; Ch. 2 CSAS; Ch. 4 MAVRIC; Ch. 12 Installing and
running SCALE).

[20] W. Gautschi, “Computational Aspects of Three-Term Recurrence
Relations,” *SIAM Rev.* 9 (1967) 24–82, DOI 10.1137/1009002.

[21] Y. Saad and M. H. Schultz, “GMRES: A Generalized Minimal Residual
Algorithm for Solving Nonsymmetric Linear Systems,” *SIAM J. Sci. Stat.
Comput.* 7(3) (1986) 856–869, DOI 10.1137/0907058.

[22] P. J. Roache, “Perspective: A Method for Uniform Reporting of Grid
Refinement Studies,” *J. Fluids Eng.* 116(3) (1994) 405–413, DOI
10.1115/1.2910291.

[23] P. D. Lax and R. D. Richtmyer, “Survey of the Stability of Linear
Finite Difference Equations,” *Commun. Pure Appl. Math.* 9(2) (1956)
267–293, DOI 10.1002/cpa.3160090206.

[24] A. D. Sokal, “Monte Carlo Methods in Statistical Mechanics:
Foundations and New Algorithms,” in *Functional Integration: Basics and
Applications* (Cargèse 1996), Plenum, New York, 1997 [VERIFY pages] —
integrated autocorrelation time and the automatic windowing procedure.

[25] Geant4 Collaboration, *Book For Application Developers*, Release
11.3 (December 2024), https://geant4.web.cern.ch — Getting Started (main
program, user initialization and action classes), Run, User Actions.

[26] OpenMC Development Team, *OpenMC User’s Guide*, “Installation and
Configuration” and “Troubleshooting”, https://docs.openmc.org.

[27] Oak Ridge National Laboratory, “How does SCALE work?” and
“Introduction to CSAS” training slides, SCALE 6.3.3 (2025),
https://www.ornl.gov/scale-training.
