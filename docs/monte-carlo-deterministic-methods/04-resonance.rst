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

.. math:: p_{NR} = exp\left\lbrack - \frac{I_{NR}}{\xi_{H}\sigma_{d} + \xi_{U}\sigma_{p}} \right\rbrack,\quad\quad I_{NR} = \int\frac{\sigma_{\gamma}\,\sigma_{b}}{\sigma_{\gamma} + \sigma_{n,r} + \sigma_{b}}\frac{dE}{E},\quad\quad\xi_{j} = 1 + \frac{\alpha_{j}\ln\alpha_{j}}{1 - \alpha_{j}}.\quad\quad(4.4)

**Wide resonance / narrow resonance infinite mass (WR, NRIM).** If the
resonance is wide compared with the energy lost in a collision with the
*absorber* (practical width
:math:`\gg \left( 1 - \alpha_{U} \right)E_{0} \approx 0.11` eV), the
absorber behaves as infinitely heavy: its scattering does not change the
energy, cancels from the balance, and [3, Eqs. 8-105 to 8-109]

.. math:: p_{WR} = exp\left\lbrack - \frac{I_{WR}}{\xi_{H}\sigma_{d}} \right\rbrack,\quad\quad I_{WR} = \int\frac{\sigma_{\gamma}\,\sigma_{d}}{\sigma_{\gamma} + \sigma_{d}}\frac{dE}{E}.\quad\quad(4.5)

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

.. figure:: media/image25.png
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
:math:`p_{\det} = 0.91537`, :math:`p_{NR} = 0.91373`,
:math:`p_{WR} = 0.91540`.

.. _e-verification-3:

4.5 (e) Verification
--------------------

**Convergence of the deterministic solution.** Halving and doubling the
energy grid changes :math:`p_{\det}` by less than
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

.. figure:: media/image26.png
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

.. figure:: media/image27.png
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

.. figure:: media/image28.png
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

.. figure:: media/image29.png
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