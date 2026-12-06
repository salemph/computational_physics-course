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
recursion :math:`x^{(n + 1)}\mathcal{= M}\left( x^{(n)} \right)`,
derives its convergence rate from the eigenvalues of
:math:`\mathcal{M}`, and shows how to accelerate it.

.. _a-theory-and-illustration-3:

5.1 (a) Theory and illustration
-------------------------------

**Linear stationary iteration.** For :math:`x^{(n + 1)} = Mx^{(n)} + b`
the error obeys :math:`e^{(n + 1)} = Me^{(n)}`, so
:math:`\parallel e^{(n)} \parallel \sim \rho(M)^{n}`, with :math:`\rho`
the spectral radius. The number of iterations to reduce the error by a
factor :math:`\epsilon` is :math:`\ln\epsilon/ln\rho` — for
:math:`\rho = 0.999` and :math:`\epsilon = 10^{- 8}`, about 18 400.

**Three accelerations, one idea.** Each replaces the slow
eigen-components of :math:`M` by something that removes them:

+------------+------------+-------------------------------------------+-------------------------------------------------------------------------------------------+
| **Method** | **Family** | **What it does**                          | **Effect on the convergence rate**                                                        |
+============+============+===========================================+===========================================================================================+
| Wielandt   | det. (also | iterate                                   | DR                                                                                        |
| shift      | MC)        | :math:`\left( A - F/k_{e} \right)^{- 1}F` | :math:`= \frac{k_{1}}{k_{0}}\  \rightarrow \ \frac{1/k_{0} - 1/k_{e}}{1/k_{1} - 1/k_{e}}` |
|            |            | instead of :math:`A^{- 1}F`               |                                                                                           |
+------------+------------+-------------------------------------------+-------------------------------------------------------------------------------------------+
| DSA (Ch.   | det.       | diffusion solve corrects the flat error   | :math:`\rho = c\  \rightarrow \ \rho \leq 0.2247c` [8]                                    |
| 2)         |            | modes                                     |                                                                                           |
+------------+------------+-------------------------------------------+-------------------------------------------------------------------------------------------+
| Krylov     | det.       | finds the best combination of             | iterations :math:`\sim \sqrt{\kappa}`-like instead of :math:`1/(1 - \rho)`; no diffusion  |
| (GMRES)    |            | :math:`r,Kr,K^{2}r,\ldots`                | operator needed [21]                                                                      |
+------------+------------+-------------------------------------------+-------------------------------------------------------------------------------------------+
| Optimal    | MC         | balances acceptance against step length   | minimises the integrated autocorrelation time :math:`\tau_{int}`                          |
| Metropolis |            |                                           |                                                                                           |
| step       |            |                                           |                                                                                           |
+------------+------------+-------------------------------------------+-------------------------------------------------------------------------------------------+

.. figure:: media/image30.png
   :width: 4.08333in

   Iteration schemes as recursions, and the convergence test that must    accompany them.

**Markov chains as recursions.** The Metropolis walker of Chapter 1 is a
recursion
:math:`\mathbf{r}^{(n + 1)}\mathcal{= M}\left( \mathbf{r}^{(n)},\xi_{n} \right)`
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
| **half-thickness** | **dominance ratio** | **power      | **Wielandt   | .. math:: k  |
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

.. figure:: media/image31.png
   :width: 3.61667in

   Convergence history for :math:`a = 100` cm: power iteration against    Wielandt shift.

**Within-group solvers** (:math:`S_{8}`, 100 mfp, 1000 cells, uniform
source):

+-------------+----------+--------------------+----------------+--------------------+--------------+
| .. math:: c | **SI     | :math:`\phi_{mid}` | **GMRES(20)    | :math:`\phi_{mid}` | **DSA        |
|             | sweeps** | **(SI)**           | sweeps**       | **(GMRES)**        | iterations** |
+=============+==========+====================+================+====================+==============+
| 0.9         | 154      | 9.999999           | 30             | 10.000000          | 10           |
+-------------+----------+--------------------+----------------+--------------------+--------------+
| 0.99        | 1356     | 99.968146          | 100            | 99.968241          | 10           |
+-------------+----------+--------------------+----------------+--------------------+--------------+
| 0.999       | 9005     | 875.920088         | 414            | 875.926700         | 10           |
+-------------+----------+--------------------+----------------+--------------------+--------------+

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

+----------------------+---------+---------+---------+-------+-------+-------+-------+-------+-------+
| :math:`\delta`       | **0.1** | **0.2** | **0.5** | **1** | **2** | **3** | **4** | **6** | **8** |
| **(bohr)**           |         |         |         |       |       |       |       |       |       |
+======================+=========+=========+=========+=======+=======+=======+=======+=======+=======+
| acceptance           | 0.98    | 0.96    | 0.89    | 0.79  | 0.61  | 0.46  | 0.35  | 0.20  | 0.12  |
+----------------------+---------+---------+---------+-------+-------+-------+-------+-------+-------+
| .. math:: \tau_{int} | 443     | 182     | 26.8    | 10.6  | 6.1   | 7.3   | 10.8  | 33.8  | 67.2  |
+----------------------+---------+---------+---------+-------+-------+-------+-------+-------+-------+

.. figure:: media/image32.png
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