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

+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+
| **Where**          | **Recurrence**                                                                        | **Family** | **Stable direction**                  |
+====================+=======================================================================================+============+=======================================+
| Random numbers     | .. math:: x_{n + 1} = g\, x_{n}\ mod\ 2^{48}                                          | MC         | exact integer arithmetic; skip-ahead  |
| (Ch. 1)            |                                                                                       |            | :math:`x_{n + k} = g^{k}x_{n}`        |
+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+
| Collision series   | collision density :math:`f_{n + 1} = c\, P^{T}f_{n}` (Neumann series)                 | MC & det.  | converges if                          |
| (Ch. 1, 3)         |                                                                                       |            | :math:`\rho\left( cP^{T} \right) < 1` |
+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+
| Power iteration    | .. math:: S^{(g + 1)} = \frac{1}{k}FL^{- 1}S^{(g)}                                    | MC & det.  | converges at rate DR                  |
| (Chs. 1, 2, 5)     |                                                                                       |            |                                       |
+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+
| Diamond-difference | .. math:: \psi_{i + 1/2} = \frac{1 - \tau/2\mu}{1 + \tau/2\mu}\psi_{i - 1/2} + \ldots | det.       | always bounded; oscillates if         |
| sweep (Ch. 2)      |                                                                                       |            | :math:`\tau > 2\mu`                   |
+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+
| Legendre           | :math:`(l + 1)P_{l + 1} = (2l + 1)\mu P_{l} - lP_{l - 1}` (DLMF 18.9.1)               | det.       | forward, for                          |
| polynomials (Ch.   |                                                                                       |            | :math:`\mu \in \lbrack - 1,1\rbrack`  |
| 2)                 |                                                                                       |            |                                       |
+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+
| Laguerre           | DLMF 18.9.13                                                                          | det.       | forward                               |
| polynomials        |                                                                                       |            |                                       |
| (hydrogen)         |                                                                                       |            |                                       |
+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+
| Exponential        | :math:`E_{n + 1}(x) = \frac{1}{n}\left\lbrack e^{- x} - xE_{n}(x) \right\rbrack`      | det.       | forward; backward unstable for        |
| integrals (CP, Ch. | (DLMF 8.19.12)                                                                        |            | :math:`n > x`                         |
| 2)                 |                                                                                       |            |                                       |
+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+
| Thomas algorithm,  | :math:`c'_{i} = c_{i}/\left( b_{i} - a_{i}c'_{i - 1} \right)`;                        | det.       | stable for diagonally dominant /      |
| Sturm sequence     | :math:`q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}`                      |            | symmetric matrices                    |
| (Ch. 2)            |                                                                                       |            |                                       |
+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+
| Numerov (App. B)   | three-term recurrence for :math:`u_{i + 1}`                                           | det.       | outward for growing, inward for       |
|                    |                                                                                       |            | decaying solutions                    |
+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+
| Slowing down in    | :math:`F_{i}` from :math:`F_{k < i}`                                                  | det.       | marching downward in energy           |
| energy (Ch. 4)     |                                                                                       |            |                                       |
+--------------------+---------------------------------------------------------------------------------------+------------+---------------------------------------+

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

+--------------------------------------------------------------------------------------+-------------------------------+-------------------------------+-------------------------------+--------------------------------+--------+
| .. math:: L                                                                          | **5**                         | **10**                        | **20**                        | **40**                         | **60** |
+======================================================================================+===============================+===============================+===============================+================================+========+
| .. math:: |\sum_{l \leq L}^{}P_{l}t^{l} - \left( 1 - 2\mu t + t^{2} \right)^{- 1/2}| | .. math:: 8.8 \times 10^{- 4} | .. math:: 1.5 \times 10^{- 4} | .. math:: 6.0 \times 10^{- 8} | .. math:: 2.4 \times 10^{- 14} | 0      |
+--------------------------------------------------------------------------------------+-------------------------------+-------------------------------+-------------------------------+--------------------------------+--------+

**Exponential integrals.** The forward values agree with SciPy’s
``expn`` to 15–16 significant figures for :math:`x = 0.5`, 5 and 20 and
all :math:`n \leq 30`.

**Skip-ahead.** :math:`10^{6}` single steps take 0.30 s in Python; the
jump takes :math:`2 \times 10^{- 5}` s and gives the identical state.

**Neumann series — Monte Carlo against the collision-probability
recurrence** (:math:`T = 2` mfp, :math:`c = 0.9`, :math:`10^{6}`
histories, 200 regions):

+---------------+-------------+-------------+-------------+-------------+-------------+-------------+--------------+--------------+
| .. math:: n   | **0**       | **1**       | **2**       | **3**       | **4**       | **5**       | **8**        | **10**       |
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

.. figure:: media/image23.png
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

.. figure:: media/image24.png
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