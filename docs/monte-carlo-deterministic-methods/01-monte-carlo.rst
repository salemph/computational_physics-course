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
  :math:`\hat{\phi} = \frac{1}{NV}\sum_{\text{tracks in }V}^{}\mathcal{l}`
  (better in thin or void regions; used in our Geant4 detectors);
- **next-event (point-detector) estimator:**
  :math:`\hat{\phi}\left( \mathbf{r}_{d} \right) = \sum\frac{p\left( \Omega \rightarrow \Omega_{d} \right)\, e^{- \tau}}{\left| \mathbf{r}_{d} - \mathbf{r} \right|^{2}}`
  (MCNP F5, SCALE pointDetector) — unbiased but with infinite variance
  if collisions can occur arbitrarily close to :math:`\mathbf{r}_{d}`
  [1, Sec. 7-7], [4].

.. figure:: media/image3.png
   :width: 4.66667in

   Analog Monte Carlo in a slab: each history is a random sequence of    free flights (straight lines) and collisions (dots) that ends in    transmission, reflection or absorption.

1.1.4 The :math:`\mathbf{k}`-eigenvalue and power iteration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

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

.. figure:: media/image4.png
   :width: 3.85in

   Power iteration: an arbitrary starting source loses its higher    harmonics generation by generation and settles into the fundamental    mode (schematic, dominance ratio 0.6).

.. figure:: media/image5.png
   :width: 4.2in

   Analog Monte Carlo :math:`k`-eigenvalue algorithm as implemented in    mc_keff.py / mc_keff.f90. 1.2 (b) Analytical scheme -------------------------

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

.. figure:: media/image6.png
   :width: 3.03333in

   Variational Monte Carlo (Metropolis) algorithm as implemented in    vmc_h.py / vmc_h.f90.


1.4 (d) Codes — Python 3 and Fortran 90
---------------------------------------
Four programs, each in both languages (full listings in Appendix C):

+-----------------+----------------------------------------------+----------------------------------+
| **Program**     | **Purpose**                                  | **Key routines**                 |
+=================+==============================================+==================================+
| ``rng.py`` /    | 48-bit LCG                                   | ``next()`` / ``rng()``: product  |
| ``rng_mod.f90`` | :math:`x_{n + 1} = 5^{19}x_{n}\ mod\ 2^{48}` | split into 24-bit halves so      |
|                 |                                              | every intermediate is            |
|                 |                                              | :math:`< 2^{49}`                 |
+-----------------+----------------------------------------------+----------------------------------+
| ``mc_keff``     | analog :math:`k`-eigenvalue, slab/sphere     | ``iso_dir``, ``bin_of``,         |
|                 |                                              | generation loop, bank resampling |
+-----------------+----------------------------------------------+----------------------------------+
| ``mc_fixed``    | beam transmission, analog / implicit capture | history loop, Russian roulette   |
+-----------------+----------------------------------------------+----------------------------------+
| ``vmc_h``       | VMC hydrogen                                 | Metropolis step, local energy,   |
|                 |                                              | blocking                         |
+-----------------+----------------------------------------------+----------------------------------+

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

+------------+-----------+------------------+--------------------------+--------+
| **Problem  | :math:`k` | .. math:: \sigma | .. math:: (k - 1)/\sigma | **time |
| [7]**      | **(MC)**  |                  |                          | (s)**  |
+============+===========+==================+==========================+========+
| PUb-1-0-SL | 0.999188  | 0.000321         | −2.53                    | 1.1    |
+------------+-----------+------------------+--------------------------+--------+
| PUb-1-0-SP | 1.000422  | 0.000371         | +1.14                    | 1.8    |
+------------+-----------+------------------+--------------------------+--------+
| Ua-1-0-SL  | 0.999760  | 0.000346         | −0.69                    | 1.3    |
+------------+-----------+------------------+--------------------------+--------+
| Ua-1-0-SP  | 1.000010  | 0.000360         | +0.03                    | 2.1    |
+------------+-----------+------------------+--------------------------+--------+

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

.. figure:: media/image7.png
   :width: 3.61667in

   Fundamental-mode flux in the one-group Godiva sphere, Monte Carlo    against diffusion theory. Diffusion predicts :math:`k = 0.952` for    this exactly critical sphere.

**Hydrogen.** VMC gives :math:`E(1.0) = - 0.500000` with zero variance,
and every other :math:`\alpha` lies above :math:`- 1/2` and on the exact
curve :math:`\alpha^{2}/2 - \alpha` within error bars (Table 1.2).

+-----------------------------------+-------------+-------------+-------------+-----------+-------------+-------------+-------------+
| .. math:: \alpha                  | **0.6**     | **0.8**     | **0.9**     | **1.0**   | **1.1**     | **1.2**     | **1.4**     |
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

.. figure:: media/image8.png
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

.. figure:: media/image9.png
   :width: 3.61667in

   Observed versus theoretical order of convergence for Monte Carlo.

**Efficiency (FOM).** Table 1.3 shows the effect of survival biasing
with Russian roulette (:math:`w_{low} = 0.1`, :math:`w_{s} = 0.5`;
:math:`10^{6}` histories, Fortran).

+-----------+-------------+--------------+-----------+--------------+------------+----------+
| :math:`T` | .. math:: c | **Tr         | **FOM     | **Tr         | **FOM      | **gain** |
| **(mfp)** |             | (analog)**   | analog**  | (implicit)** | implicit** |          |
+===========+=============+==============+===========+==============+============+==========+
| 2         | 0.9         | 0.35641(48)  | 4.4×10⁶   | 0.35697(41)  | 6.7×10⁶    | 1.5      |
+-----------+-------------+--------------+-----------+--------------+------------+----------+
| 5         | 0.9         | 0.07665(27)  | 4.7×10⁵   | 0.07682(19)  | 7.5×10⁵    | 1.6      |
+-----------+-------------+--------------+-----------+--------------+------------+----------+
| 10        | 0.9         | 0.005543(74) | 2.3×10⁴   | 0.005624(42) | 6.4×10⁴    | 2.8      |
+-----------+-------------+--------------+-----------+--------------+------------+----------+
| 10        | 0.5         | 0.000125(11) | 2.0×10³   | 0.000153(9)  | 3.1×10³    | 1.5      |
+-----------+-------------+--------------+-----------+--------------+------------+----------+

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

.. figure:: media/image10.png
   :width: 5.36667in

   Pitfall: :math:`k_{g}` converges long before the source distribution;    the Shannon entropy reveals it.

**Pitfall 2 — correlated generations make error bars too small.** The
textbook error :math:`s/\sqrt{n_{active}}` assumes independent
generations; power iteration correlates them. We ran 30 independent
replicas of the 60 cm slab (:math:`N = 500`, 60 inactive, 200 active)
and compared the *true* scatter of the replica means with the *quoted*
:math:`\sigma`:

+-------------------+-------------------+------------------------+-----------+
| **Tally**         | **quoted**        | **true**               | **ratio** |
|                   | :math:`\sigma`    | :math:`\sigma`         |           |
|                   | **(mean of 30)**  | **(spread of 30        |           |
|                   |                   | replicas)**            |           |
+===================+===================+========================+===========+
| :math:`k_{eff}`   | 0.00598           | 0.00618                | **1.03**  |
| (global)          |                   |                        |           |
+-------------------+-------------------+------------------------+-----------+
| flux in bin 2 of  | 0.00911           | 0.0711                 | **7.8**   |
| 20 (local)        |                   |                        |           |
+-------------------+-------------------+------------------------+-----------+

The global :math:`k` is almost insensitive, but the local flux has a
lag-1 autocorrelation of 0.74 between generations and its error bar is
too small by a factor of eight. This is the classic real-world failure
of Monte Carlo criticality calculations [11].

**Pitfall 3 — correlated Markov-chain samples (VMC).** With a small
Metropolis step (:math:`\delta = 0.2`, acceptance 0.96) the naive error
of :math:`E` is :math:`2.0 \times 10^{- 4}`, but the blocking analysis
plateaus at :math:`2.8 \times 10^{- 3}` — **14 times larger**. Always
analyse the error as a function of block size and quote the plateau.

.. figure:: media/image11.png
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

.. figure:: media/image12.png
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
:math:`s = - ln\xi/\Sigma_{t}`, directions isotropically, events by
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

