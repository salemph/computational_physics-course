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

+----------------+---------------------------------------+-----------------------+---------------------------------+----------------------+
| **Kind**       | **Quantity**                          | **Converges if**      | **Rate**                        | **Test**             |
+================+=======================================+=======================+=================================+======================+
| Discretisation | :math:`u_{h} \rightarrow u` as        | consistent **and**    | .. math:: O\left( h^{p} \right) | observed order,      |
|                | :math:`h \rightarrow 0`               | stable (Lax) [23]     |                                 | Richardson, GCI [22] |
+----------------+---------------------------------------+-----------------------+---------------------------------+----------------------+
| Iteration      | .. math:: x^{(n)} \rightarrow x_{h}   | .. math:: \rho(M) < 1 | .. math:: \rho^{n}              | spectral radius,     |
|                |                                       |                       |                                 | residual (Ch. 5)     |
+----------------+---------------------------------------+-----------------------+---------------------------------+----------------------+
| Statistical    | .. math:: {\bar{G}}_{N} \rightarrow G | finite variance (CLT) | .. math:: N^{- 1/2}             | coverage, VOV, FOM   |
|                |                                       |                       |                                 | stability            |
+----------------+---------------------------------------+-----------------------+---------------------------------+----------------------+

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

+-----------+----------------+--------------------------------+--------------------------------+---------------------------------+
| **cells** | .. math:: \tau | **explicit Euler**             | **implicit (step)**            | **diamond difference**          |
+===========+================+================================+================================+=================================+
| 1         | 4.0            | −7.0                           | 0.111                          | −0.600                          |
+-----------+----------------+--------------------------------+--------------------------------+---------------------------------+
| 2         | 2.0            | +9.0                           | 0.0400                         | 0.111                           |
+-----------+----------------+--------------------------------+--------------------------------+---------------------------------+
| 4         | 1.0            | 1.0                            | 0.0123                         | 0.0                             |
+-----------+----------------+--------------------------------+--------------------------------+---------------------------------+
| 8         | 0.5            | 0.0                            | .. math:: 3.91 \times 10^{- 3} | .. math:: 1.52 \times 10^{- 4}  |
+-----------+----------------+--------------------------------+--------------------------------+---------------------------------+
| 32        | 0.125          | .. math:: 1.00 \times 10^{- 4} | .. math:: 7.92 \times 10^{- 4} | .. math:: 3.22 \times 10^{- 4}  |
+-----------+----------------+--------------------------------+--------------------------------+---------------------------------+
| 256       | 0.0156         | .. math:: 2.95 \times 10^{- 4} | .. math:: 3.79 \times 10^{- 4} | .. math:: 3.352 \times 10^{- 4} |
+-----------+----------------+--------------------------------+--------------------------------+---------------------------------+

*Table 6.1 — Consistent schemes, different stability.* Explicit Euler
gives −7, +9 and 1 for coarse cells (:math:`r > 2`, unstable) and
converges only once :math:`r < 2`; the implicit scheme is stable but
first order (still 13% high at 256 cells); diamond difference is stable
and second order but *oscillates* (negative at one cell, zero at four) —
the negative-flux pitfall of Chapter 2.

.. figure:: media/image33.png
   :width: 3.73333in

   Lax equivalence: consistency plus stability gives convergence; the    shaded region is where explicit Euler is unstable.

**Do Monte Carlo error bars mean what they say?** (1000 replicas each;
Fortran and Python identical):

+------------------+-----------+-------------------------------------------+-------------------------------------------+-----------+----------+--------------+
| **problem**      | :math:`N` | .. math:: P\left( |err| < 1\sigma \right) | .. math:: P\left( |err| < 2\sigma \right) | **mean**  | **mean   | **zero-score |
|                  | **per     |                                           |                                           | :math:`R` | VOV**    | replicas**   |
|                  | replica** |                                           |                                           |           |          |              |
+==================+===========+===========================================+===========================================+===========+==========+==============+
| :math:`T = 2`,   | 1000      | 0.690                                     | 0.962                                     | 0.080     | 0.005    | 0            |
| :math:`c = 0`,   |           |                                           |                                           |           |          |              |
| analog           |           |                                           |                                           |           |          |              |
+------------------+-----------+-------------------------------------------+-------------------------------------------+-----------+----------+--------------+
| :math:`T = 2`,   | 1000      | 0.680                                     | 0.943                                     | 0.043     | 0.0004   | 0            |
| :math:`c = 0.9`, |           |                                           |                                           |           |          |              |
| analog           |           |                                           |                                           |           |          |              |
+------------------+-----------+-------------------------------------------+-------------------------------------------+-----------+----------+--------------+
| :math:`T = 5`,   | 1000      | 0.660                                     | 0.954                                     | 0.111     | 0.010    | 0            |
| :math:`c = 0.9`, |           |                                           |                                           |           |          |              |
| analog           |           |                                           |                                           |           |          |              |
+------------------+-----------+-------------------------------------------+-------------------------------------------+-----------+----------+--------------+
| :math:`T = 5`,   | 1000      | 0.682                                     | 0.950                                     | 0.077     | 0.010    | 0            |
| :math:`c = 0.9`, |           |                                           |                                           |           |          |              |
| implicit capture |           |                                           |                                           |           |          |              |
+------------------+-----------+-------------------------------------------+-------------------------------------------+-----------+----------+--------------+
| :math:`T = 10`,  | 2000      | **0.096**                                 | **0.100**                                 | 0.99      | **0.98** | **0.90**     |
| :math:`c = 0`,   |           |                                           |                                           |           |          |              |
| analog           |           |                                           |                                           |           |          |              |
+------------------+-----------+-------------------------------------------+-------------------------------------------+-----------+----------+--------------+
| *theory          |           | *0.683*                                   | *0.954*                                   |           |          |              |
| (normal)*        |           |                                           |                                           |           |          |              |
+------------------+-----------+-------------------------------------------+-------------------------------------------+-----------+----------+--------------+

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

+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| **Method**         | **Quantity**              | **Theory**                          | **Observed**                                   | **Chapter** |
+====================+===========================+=====================================+================================================+=============+
| Monte Carlo (any   | RMS error vs :math:`N`    | −1/2                                | −0.493                                         | 1           |
| estimator)         |                           |                                     |                                                |             |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Diamond difference | :math:`k` vs :math:`h`    | 2                                   | 1.995–2.002                                    | 2           |
| (:math:`S_{N}`)    |                           |                                     |                                                |             |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Gauss–Legendre     | :math:`k` vs :math:`N`    | algebraic                           | −2.10                                          | 2           |
| :math:`S_{N}`,     |                           |                                     |                                                |             |
| vacuum slab        |                           |                                     |                                                |             |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Double-Gauss       | :math:`k` vs :math:`N`    | spectral-like                       | :math:`10^{- 2} \rightarrow 5 \times 10^{- 7}` | 2           |
| :math:`S_{N}`      |                           |                                     | from :math:`S_{4}` to :math:`S_{8}`            |             |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Finite-volume      | :math:`k` vs :math:`h`    | 2                                   | 2.000                                          | 2           |
| diffusion          |                           |                                     |                                                |             |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Collision          | :math:`k` vs :math:`h`    | 2                                   | ≈ 2                                            | 2           |
| probability (flat  |                           |                                     |                                                |             |
| source)            |                           |                                     |                                                |             |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Finite             | :math:`E_{n}` vs          | 2                                   | 1.999                                          | 2           |
| differences,       | :math:`h`                 |                                     |                                                |             |
| hydrogen           |                           |                                     |                                                |             |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Numerov, hydrogen  | :math:`E_{1}` vs          | 4                                   | 3.997                                          | App. B      |
| (series start)     | :math:`h`                 |                                     |                                                |             |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Numerov, naive     | :math:`E_{1}` vs          | (4)                                 | 1.97                                           | App. B      |
| start              | :math:`h`                 |                                     |                                                |             |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Source iteration   | error per sweep           | .. math:: \rho = c                  | :math:`\rho = c` to 4 digits                   | 2           |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| DSA                | error per sweep           | .. math:: \rho \leq 0.2247c         | 0.079–0.197                                    | 2           |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Power iteration    | error per outer           | DR                                  | :math:`\propto 1/(1 - DR)` iterations          | 5           |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Neumann series     | .. math:: T_{n + 1}/T_{n} | .. math:: \rho\left( cP^{T} \right) | 0.704717 = 0.704717                            | 3           |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+
| Deterministic      | :math:`p` vs              | 2                                   | converged to :math:`10^{- 6}`                  | 4           |
| slowing down       | :math:`\Delta u`          |                                     |                                                |             |
+--------------------+---------------------------+-------------------------------------+------------------------------------------------+-------------+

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
