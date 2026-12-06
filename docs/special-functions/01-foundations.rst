Part 0 — Common foundations
===========================

What a “special function” is
----------------------------

Special functions are functions that have established names and
notations because of their importance in analysis, physics and
engineering; the term is defined by consensus rather than formally. In
the narrow sense used here they are the *special functions of
mathematical physics*: solutions of the ordinary differential equations
obtained when a partial differential equation (Laplace, Helmholtz,
Schrödinger, wave, heat) is solved by separation of variables [EoM; DLMF
Ch. 10, 14, 18; Lebedev 1965]. The standard modern reference is the
DLMF, the online version of the *NIST Handbook of Mathematical
Functions* (Olver et al. 2010), which continues Abramowitz & Stegun
(1964).

.. figure:: media/image1.png
   :width: 5.83333in

   Separation of variables leads from the Schrödinger equation to the    four families of this course.

Sturm–Liouville structure
-------------------------

All four ordinary differential equations are of Sturm–Liouville form

.. math:: - \left( p(x)\, y' \right)' + q(x)\, y = \lambda\, w(x)\, y,

with a positive weight :math:`w`. On an interval with suitable boundary
conditions the eigenfunctions are **orthogonal** with weight :math:`w`,
the eigenvalues are real and simple, and the :math:`n`-th eigenfunction
has :math:`n` nodes (Sturm oscillation theorem). Orthogonality is
therefore a built-in verification tool for every numerical solution in
this course.

+--------------------------+---------------------------------+-----------------------------+--------------------------------+---------------------+
| **Family**               | .. math:: p(x)                  | .. math:: w(x)              | **interval**                   | **singular points** |
+==========================+=================================+=============================+================================+=====================+
| Laguerre                 | .. math:: x^{\alpha + 1}e^{- x} | .. math:: x^{\alpha}e^{- x} | .. math:: \lbrack 0,\infty)    | regular at 0,       |
| :math:`L_{n}^{(\alpha)}` |                                 |                             |                                | irregular at        |
|                          |                                 |                             |                                | :math:`\infty`      |
+--------------------------+---------------------------------+-----------------------------+--------------------------------+---------------------+
| Legendre                 | .. math:: 1 - x^{2}             | 1                           | .. math:: \lbrack - 1,1\rbrack | regular at          |
| :math:`P_{l}^{m}`        |                                 |                             |                                | :math:`\pm 1`       |
+--------------------------+---------------------------------+-----------------------------+--------------------------------+---------------------+
| Bessel :math:`J_{m}(kr)` | .. math:: r                     | .. math:: r                 | .. math:: \lbrack 0,a\rbrack   | regular at 0        |
+--------------------------+---------------------------------+-----------------------------+--------------------------------+---------------------+
| spherical Bessel         | .. math:: r^{2}                 | .. math:: r^{2}             | .. math:: \lbrack 0,a\rbrack   | regular at 0        |
| :math:`j_{l}(kr)`        |                                 |                             |                                |                     |
+--------------------------+---------------------------------+-----------------------------+--------------------------------+---------------------+

Liouville normal form — the bridge to Numerov
---------------------------------------------

Numerov’s method (first course, Part I) integrates equations of the form
:math:`u'' = - k^{2}(x)\, u` without a first-derivative term. A
Sturm–Liouville equation is brought to this form by a change of the
dependent variable; in all our cases it is a multiplication by a power
of the coordinate:

+--------------+-----------------------------------------+-----------------------------------------------------------------------------------------------------------+
| **Equation** | **Substitution**                        | **Normal form**                                                                                           |
+==============+=========================================+===========================================================================================================+
| hydrogen,    | .. math:: u = rR                        | .. math:: u'' = \left\lbrack \frac{l(l + 1)}{r^{2}} - \frac{2}{r} - 2E \right\rbrack u                    |
| radial       |                                         |                                                                                                           |
+--------------+-----------------------------------------+-----------------------------------------------------------------------------------------------------------+
| polar angle  | .. math:: u = \sqrt{\sin\theta}\,\Theta | .. math:: u'' = - \left\lbrack \lambda + \frac{1}{4} + \frac{1/4 - m^{2}}{\sin^{2}\theta} \right\rbrack u |
+--------------+-----------------------------------------+-----------------------------------------------------------------------------------------------------------+
| cylindrical  | .. math:: u = \sqrt{r}\, R              | .. math:: u'' = - \left\lbrack 2E - \frac{m^{2} - 1/4}{r^{2}} \right\rbrack u                             |
| radial       |                                         |                                                                                                           |
+--------------+-----------------------------------------+-----------------------------------------------------------------------------------------------------------+
| spherical    | .. math:: u = rR                        | .. math:: u'' = - \left\lbrack 2E - \frac{l(l + 1)}{r^{2}} \right\rbrack u                                |
| radial       |                                         |                                                                                                           |
+--------------+-----------------------------------------+-----------------------------------------------------------------------------------------------------------+

The two “square-root” transformations were verified symbolically (sympy
residual = 0). They are exact, but they have a hidden cost discussed
below: they make the solution **non-analytic** at the singular point.

Three-term recurrences and their stability
------------------------------------------

Every family in this course satisfies a three-term recurrence in its
index, for example

.. math:: J_{n + 1}(x) = \frac{2n}{x}J_{n}(x) - J_{n - 1}(x),\quad\quad(l + 1)P_{l + 1} = (2l + 1)xP_{l} - lP_{l - 1}.

Recurrences are the fastest and usually the most accurate way to compute
special functions — *provided they are run in the right direction*. A
second-order difference equation has two independent solutions
:math:`f_{n}`, :math:`g_{n}`. If :math:`f_{n}/g_{n} \rightarrow 0` as
:math:`n \rightarrow \infty`, :math:`f` is called **minimal** and
:math:`g` **dominant**. Round-off errors excite the dominant solution,
so (Gautschi 1967; DLMF §3.6):

- a **dominant** solution can be computed **forwards** (Legendre
  :math:`P_{l}`, Laguerre :math:`L_{n}`, :math:`Y_{n}`, :math:`y_{l}`);
- a **minimal** solution must be computed **backwards**.
  :math:`J_{n}(x)` and :math:`j_{l}(x)` are minimal once :math:`n > x`.
  **Miller’s algorithm** (Miller 1952; error analysis Olver 1964) starts
  far above the wanted index with arbitrary values, recurs downwards
  (the wanted solution grows in that direction), and fixes the scale
  with a known value or sum.

.. figure:: media/image2.png
   :width: 5.83333in

   Minimal and dominant solutions of the Bessel recurrence, and the    resulting rule.

.. figure:: media/image3.png
   :width: 3.20833in

   Logic chart: choosing the direction of a recurrence; Miller’s    algorithm.

Gaussian quadrature
-------------------

The zeros of orthogonal polynomials are the nodes of Gaussian
quadrature: an :math:`n`-point rule
:math:`\int w(x)f(x)\, dx \approx \sum_{i}^{}w_{i}f\left( x_{i} \right)`
is exact for polynomials of degree :math:`\leq 2n - 1` (DLMF §3.5(v)).
Nodes are found either by Newton’s method on :math:`p_{n}` with good
initial guesses, or as eigenvalues of the symmetric tridiagonal Jacobi
matrix built from the recurrence coefficients (Golub & Welsch 1969). We
use Newton (in both languages) and Golub–Welsch (Python) as an
independent check. Gauss rules converge **exponentially** for analytic
integrands — a property we use both as a verification and as an example
of error analysis.

.. figure:: media/image4.png
   :width: 2.625in

   Logic chart of the Gauss-rule generator.

Numerov near a regular singular point: the Frobenius start and the start fault
------------------------------------------------------------------------------

Near :math:`r = 0` the solutions of the normal-form equations behave
like :math:`r^{s}`, where :math:`s` solves the indicial equation:

+-----------------+----------------------------+----------------------------+------------+
| **Problem**     | **regular solution**       | **irregular solution**     | :math:`u`  |
|                 |                            |                            | **analytic |
|                 |                            |                            | at 0?**    |
+=================+============================+============================+============+
| hydrogen /      | .. math:: r^{l + 1}        | .. math:: r^{- l}          | **yes**    |
| spherical well  |                            |                            |            |
+-----------------+----------------------------+----------------------------+------------+
| circular well   | .. math:: r^{m + 1/2}      | :math:`r^{- m + 1/2}` (or  | **no**     |
| (index          |                            | :math:`r^{1/2}\ln r` for   |            |
| :math:`m`)      |                            | :math:`m = 0`)             |            |
+-----------------+----------------------------+----------------------------+------------+
| polar angle     | .. math:: \theta^{m + 1/2} | :math:`\theta^{- m + 1/2}` | **no**     |
| (index          |                            | (log for :math:`m = 0`)    |            |
| :math:`m`)      |                            |                            |            |
+-----------------+----------------------------+----------------------------+------------+

**Frobenius start.** Inserting :math:`u = r^{s}\sum_{k}^{}a_{k}r^{k}`
into the equation gives a recurrence for the :math:`a_{k}`; with 25–40
terms the series is accurate to machine precision for small :math:`r`.
The series values provide the starting values that Numerov needs (fault
no. 2 of the first course).

**The start fault.** A useful way to understand what goes wrong near
:math:`r = 0` is the following argument. Suppose that near
:math:`r \approx h` the computation makes a *relative* error
:math:`\delta`. Such a local error adds a small multiple of the
**irregular** solution to the computed one, with amplitude

.. math:: \alpha\mspace{6mu} \sim \mspace{6mu}\delta\mspace{6mu}\frac{u_{\text{reg}}(h)}{u_{\text{irr}}(h)}\mspace{6mu} = \mspace{6mu}\delta\, h^{\, s_{\text{reg}} - s_{\text{irr}}},

and the error in the eigenvalue is proportional to :math:`\alpha`. Two
mechanisms produce an :math:`h`-independent :math:`\delta`:

1. **Non-analytic solution, start at the first grid nodes.** For
   :math:`u \propto r^{m + 1/2}`, the Numerov stencil centred at node
   :math:`j` has a relative defect that depends on :math:`j` but **not
   on** :math:`h` (figure below, panel b), because
   :math:`u^{(6)} \propto r^{m - 11/2}`. Hence :math:`\delta = O(1)` and
   the eigenvalue error is :math:`O\left( h^{2m} \right)`: **no
   convergence for** :math:`m = 0`\ **, second order for**
   :math:`m = 1`\ **, fourth order only for** :math:`m \geq 2`\ **.**
2. **Analytic solution, “naive” textbook start**
   :math:`u_{0} = 0,\ u_{1} = h^{l + 1}` with :math:`c_{0}u_{0}` taken
   as :math:`0`. The correct value of
   :math:`c_{0}u_{0} = \lim_{r \rightarrow 0}\left( u + \frac{h^{2}}{12}k^{2}u \right)`
   is *not* zero when :math:`k^{2}u` has a finite limit at :math:`r = 0`
   — this happens for the Coulomb term with :math:`l = 0` and for the
   centrifugal term with :math:`l = 1`. The resulting defect gives order
   :math:`h^{2}` (hydrogen s states) and :math:`h^{3}` (p states).

**The cure** is simple: evaluate the Frobenius series on
:math:`\left\lbrack 0,r_{s} \right\rbrack` for a *fixed* :math:`r_{s}`
(independent of :math:`h`; we use :math:`r_{s} = 1/8`,
:math:`\theta_{s} = 0.4` or :math:`r_{s} = 0.25`) and start Numerov from
there. The solution is then smooth on the Numerov interval and fourth
order is restored in every case. This “start fault and its cure” is the
central numerical lesson of this course; each chapter demonstrates it.

.. figure:: media/image5.png
   :width: 5.83333in

   (a) Regular and irregular solutions for :math:`m = 0`. (b) Relative    defect of the Numerov stencil applied to the exact solution near the    origin: for :math:`\sqrt{r}J_{m}` it does not decrease with :math:`h`    (curves for :math:`h = 0.02` and :math:`0.005` coincide), for the    analytic :math:`rj_{1}` it is tiny. (c) The cure: Frobenius series up    to a fixed :math:`r_{s}`, Numerov beyond.

Verification and error-analysis toolkit
---------------------------------------

Each program applies the following checks, which the student should
regard as compulsory for any numerical work on special functions:

+-----------------------------------------------------+-----------------------------------+
| **Check**                                           | **What it tests**                 |
+=====================================================+===================================+
| comparison with a 50-digit reference (mpmath)       | absolute accuracy of the function |
|                                                     | values                            |
+-----------------------------------------------------+-----------------------------------+
| independent identity (Jacobi–Anger, cross product,  | correctness without any reference |
| :math:`\sum w_{i}`, closed forms)                   | software                          |
+-----------------------------------------------------+-----------------------------------+
| comparison with SciPy / Fortran intrinsic           | independent implementation        |
| ``bessel_jn``                                       |                                   |
+-----------------------------------------------------+-----------------------------------+
| normalisation :math:`\int u^{2} = 1` (Simpson)      | eigenfunction scale; Simpson has  |
|                                                     | :math:`O\left( h^{4} \right)`     |
|                                                     | error, consistent with Numerov    |
+-----------------------------------------------------+-----------------------------------+
| comparison with the exact eigenfunction built from  | shape of the numerical solution   |
| Part A                                              |                                   |
+-----------------------------------------------------+-----------------------------------+
| orthogonality, parity, node count                   | Sturm–Liouville structure         |
+-----------------------------------------------------+-----------------------------------+
| expectation values (:math:`\langle r\rangle`,       | physics content of the            |
| :math:`\langle r^{2}\rangle`,                       | wavefunction                      |
| :math:`\langle\cos^{2}\theta\rangle`, virial        |                                   |
| theorem)                                            |                                   |
+-----------------------------------------------------+-----------------------------------+
| observed order :math:`p` from a sequence of grids   | correct implementation of a       |
|                                                     | 4th-order method                  |
+-----------------------------------------------------+-----------------------------------+
| Richardson extrapolation                            | consistency of the :math:`h^{4}`  |
| :math:`E_{R} = \left( 16E_{h/2} - E_{h} \right)/15` | error model                       |
+-----------------------------------------------------+-----------------------------------+
| round-off floor, box-size truncation                | limits of attainable accuracy     |
+-----------------------------------------------------+-----------------------------------+
