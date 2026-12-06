Part I — The Numerov method
===========================

The mathematical problem
------------------------

Numerov’s method (Boris Numerov, 1924) integrates second-order linear
ODEs **without a first-derivative term**,

.. math:: y''(x) = - g(x)\, y(x) + s(x),

which is exactly the structure of the one-dimensional (or radial)
Schrödinger equation with :math:`g = k^{2}`, :math:`s = 0`. It is a
three-point, two-step, **fourth-order** method that costs essentially
the same as the simplest second-order finite-difference scheme.

Derivation
----------

Introduce a uniform grid :math:`x_{n} = x_{0} + nh` and write
:math:`y_{n} = y\left( x_{n} \right)`. Taylor-expand forwards and
backwards:

.. math:: y_{n \pm 1} = y_{n} \pm hy'_{n} + \frac{h^{2}}{2}y''_{n} \pm \frac{h^{3}}{6}y'''_{n} + \frac{h^{4}}{24}y_{n}^{(4)} \pm \frac{h^{5}}{120}y_{n}^{(5)} + \frac{h^{6}}{720}y_{n}^{(6)} + \ldots

Adding the two expansions, **all odd derivatives cancel**:

.. math:: y_{n + 1} - 2y_{n} + y_{n - 1} = h^{2}y''_{n} + \frac{h^{4}}{12}y_{n}^{(4)} + \frac{h^{6}}{360}y_{n}^{(6)} + O\left( h^{8} \right).

Truncating after :math:`h^{2}y''_{n}` gives the ordinary second-order
central difference. Numerov’s trick is to keep the :math:`h^{4}` term
and *eliminate* the fourth derivative by applying the same central
difference to :math:`y''` itself:

.. math:: y_{n}^{(4)} = \frac{y''_{n + 1} - 2y''_{n} + y''_{n - 1}}{h^{2}} - \frac{h^{2}}{12}y_{n}^{(6)} + O\left( h^{4} \right).

Substituting this into the previous equation:

.. math:: y_{n + 1} - 2y_{n} + y_{n - 1} = \frac{h^{2}}{12}\left( y''_{n + 1} + 10\, y''_{n} + y''_{n - 1} \right) - \frac{h^{6}}{240}\, y_{n}^{(6)} + O\left( h^{8} \right).

Now use the differential equation, :math:`y'' = - g\, y`, at the three
nodes. Collecting the unknown :math:`y_{n + 1}` on the left gives the
**Numerov recursion**:

.. math:: \boxed{\mspace{6mu} y_{n + 1}\left( 1 + \frac{h^{2}}{12}g_{n + 1} \right) = 2\, y_{n}\left( 1 - \frac{5h^{2}}{12}g_{n} \right) - y_{n - 1}\left( 1 + \frac{h^{2}}{12}g_{n - 1} \right)\mspace{6mu}}

With the abbreviation :math:`c_{n} = 1 + h^{2}g_{n}/12` this is written
compactly — and this is literally the line that appears in every code of
this unit —

.. math:: y_{n + 1} = \frac{\left( 12 - 10\, c_{n} \right)\, y_{n} - c_{n - 1}\, y_{n - 1}}{c_{n + 1}}.

The same formula run “backwards” (solve for :math:`y_{n - 1}`)
integrates from right to left; this is used in Problems 2 and 3.

.. figure:: media/image2.png
   :width: 5.83333in

   Illustration of the Numerov stencil. Two known values (blue) and the    potential at three points give the new value (orange). The weights    1–10–1 of the :math:`k^{2}\psi` terms are what raise the accuracy    from second to fourth order.

Physical and geometrical interpretation
---------------------------------------

- The left-hand side :math:`y_{n + 1} - 2y_{n} + y_{n - 1}` measures the
  **curvature** of :math:`\psi` on the grid. The Schrödinger equation
  says that curvature equals :math:`- k^{2}\psi`: the wavefunction bends
  *towards* the axis where :math:`E > V` (oscillation) and *away* from
  it where :math:`E < V` (exponential behaviour).
- Plain finite differences evaluate that curvature only at the centre
  point. Numerov averages it with weights :math:`1:10:1` — a
  Simpson-like weighting — so that the leading error term cancels.
- Because the scheme is linear in :math:`y`, the overall scale of the
  starting values is irrelevant: a wavefunction is defined up to a
  constant, which is fixed afterwards by **normalisation**.

Error of the method
-------------------

**Local truncation error.** One step commits an error

.. math:: \tau = - \frac{h^{6}}{240}\,\psi^{(6)}\left( x_{n} \right) + O\left( h^{8} \right).

**Global error.** The local error is a defect in a *second-difference*
equation. Dividing by :math:`h^{2}` it acts like a spurious source of
size :math:`\tau/h^{2} = O\left( h^{4} \right)` in :math:`\psi''`,
which, integrated twice over a fixed interval, produces a global error

.. math:: \varepsilon_{\text{global}} = O\left( h^{4} \right).

Halving :math:`h` therefore reduces the error by :math:`2^{4} = 16`. The
observed ratio 16 is the fingerprint we look for in all convergence
tables of this unit.

**Starting-value error.** An error :math:`\delta` in the second starting
value :math:`y_{1}` is equivalent to an error :math:`\delta/h` in the
initial slope, which propagates to a global error :math:`O(\delta/h)`.
To keep fourth-order accuracy one needs
:math:`\delta = O\left( h^{5} \right)`. A first-order Taylor start
:math:`y_{1} = y_{0} + hy'_{0}` has
:math:`\delta = O\left( h^{3} \right)` and spoils the method down to
:math:`O\left( h^{2} \right)` — demonstrated numerically in Problem 1.

**Phase (dispersion) error.** For constant :math:`k` the exact discrete
solution is :math:`e^{\pm ik_{h}x}` with

.. math:: \cos\left( k_{h}h \right) = \frac{1 - \frac{5}{12}(kh)^{2}}{1 + \frac{1}{12}(kh)^{2}}\quad \Rightarrow \quad k_{h} = k\left\lbrack 1 + \frac{(kh)^{4}}{480} + \ldots \right\rbrack.

The numerical wave runs slightly faster than the true wave; after a
distance :math:`X` the phase error is :math:`k^{5}h^{4}X/480`. Rule of
thumb: use at least 20–30 grid points per de Broglie wavelength.

**Round-off error.** Every step adds an error of order machine precision
:math:`\epsilon \approx 10^{- 16}` times :math:`|\psi|`. Accumulated
over :math:`N \propto 1/h` steps of a second-order recursion, the
round-off contribution grows roughly like :math:`\epsilon/h^{2}`. Total
error :math:`\approx Ah^{4} + B\epsilon/h^{2}` therefore has a minimum;
below an optimal :math:`h` (here around :math:`h \sim 10^{- 3}`)
refining the grid makes things *worse*. All convergence plots below show
this floor at the level :math:`10^{- 11}`–:math:`10^{- 12}`.

Strengths and faults (limitations) of the Numerov method
--------------------------------------------------------

The method is elegant and accurate, *nevertheless* it has well-defined
faults which every user must know. Each of them is met — and cured — in
one of the three problems.

+-------+----------------------------------------------+-------------------------------+-----------------------------+
| **#** | **Fault / limitation**                       | **Consequence**               | **Cure used in this unit**  |
+=======+==============================================+===============================+=============================+
| 1     | Only for :math:`y'' = - gy + s` (no          | Equations with first          | All three problems already  |
|       | :math:`y'` term)                             | derivatives must first be     | have this form              |
|       |                                              | transformed                   |                             |
|       |                                              | (e.g. :math:`R(r) = u(r)/r`   |                             |
|       |                                              | in the radial problem)        |                             |
+-------+----------------------------------------------+-------------------------------+-----------------------------+
| 2     | Not self-starting: needs :math:`y_{0}`       | An inaccurate :math:`y_{1}`   | Exact or asymptotic start   |
|       | **and** :math:`y_{1}`                        | degrades the order from 4 to  | values (Problem 1, Part A)  |
|       |                                              | 2                             |                             |
+-------+----------------------------------------------+-------------------------------+-----------------------------+
| 3     | Assumes a smooth potential:                  | A step in :math:`V` (barrier  | Edge nodes, one-sided       |
|       | :math:`\psi^{(6)}` must exist                | edge) drops the order to 2    | :math:`V`, jump correction  |
|       |                                              |                               | (Problem 2)                 |
+-------+----------------------------------------------+-------------------------------+-----------------------------+
| 4     | Unstable when integrating **into** a         | Growing exponential           | Two-sided shooting with     |
|       | classically forbidden region                 | :math:`e^{+ \kappa x}` swamps | matching (Problem 3)        |
|       |                                              | the physical decaying one     |                             |
+-------+----------------------------------------------+-------------------------------+-----------------------------+
| 5     | Requires                                     | For deep forbidden regions    | Choose :math:`h` so that    |
|       | :math:`c_{n} = 1 + h^{2}k_{n}^{2}/12 \neq 0` | with coarse :math:`h` the     | :math:`h^{2}k^{2} \gg - 12` |
|       |                                              | scheme breaks down            | (i.e. small in magnitude)   |
+-------+----------------------------------------------+-------------------------------+-----------------------------+
| 6     | Uniform grid only                            | Singular or long-range        | (Logarithmic grid + change  |
|       |                                              | potentials need very many     | of variable — not needed    |
|       |                                              | points                        | here)                       |
+-------+----------------------------------------------+-------------------------------+-----------------------------+
| 7     | It is an *integrator*, not an eigenvalue     | Energies must be found by     | Energy scan + bisection +   |
|       | solver                                       | shooting + root finding;      | node counting (Problems 1,  |
|       |                                              | levels can be missed          | 3)                          |
+-------+----------------------------------------------+-------------------------------+-----------------------------+
| 8     | Round-off floor                              | Error stops decreasing for    | Use :math:`h` near the      |
|       |                                              | very small :math:`h`          | optimum; Richardson         |
|       |                                              |                               | extrapolation               |
+-------+----------------------------------------------+-------------------------------+-----------------------------+
| 9     | Free-particle (continuum) states are not     | :math:`\int\psi^{*}\psi\, dx` | Box normalisation (Problem  |
|       | square-integrable                            | diverges                      | 1) or flux normalisation    |
|       |                                              |                               | (Problem 2)                 |
+-------+----------------------------------------------+-------------------------------+-----------------------------+

How eigenvalues are found: the shooting idea
--------------------------------------------

For a bound state the energy is unknown. We guess :math:`E`, integrate
from one boundary where :math:`\psi` is known, and check whether the
other boundary condition is satisfied. The miss distance is a continuous
function of :math:`E` whose zeros are the eigenvalues. They are
bracketed by a coarse scan and refined by bisection, which halves the
uncertainty in each step and cannot fail once a sign change is found.

.. figure:: media/image3.png
   :width: 5.83333in

   The shooting method for a particle in a box: (a) trial solutions for    three energies, (b) the end value :math:`\psi(L;E)` as a function of    the trial energy; its zeros are the eigenvalues.

Generic logic chart of the Numerov integrator
---------------------------------------------

.. figure:: media/image4.png
   :width: 3.46528in

   Logic chart of the Numerov integrator used as a subroutine by all    three programs.

Tools for verification and error analysis used throughout
---------------------------------------------------------

**Normalisation** with the composite Simpson rule (error
:math:`O\left( h^{4} \right)`, consistent with Numerov):

.. math:: \int_{x_{0}}^{x_{N}}|\psi|^{2}dx \approx \frac{h}{3}\left\lbrack \,\left| \psi_{0} \right|^{2} + 4\sum_{\text{odd }n}^{}\left| \psi_{n} \right|^{2} + 2\sum_{\text{even }n}^{}\left| \psi_{n} \right|^{2} + \left| \psi_{N} \right|^{2} \right\rbrack,\quad\quad\psi \leftarrow \frac{\psi}{\sqrt{\int|\psi|^{2}dx}}.

**Observed order of convergence.** If
:math:`\varepsilon(h) \approx Ch^{p}` then
:math:`\log\varepsilon = logC + p\log h`; :math:`p` is obtained as the
least-squares slope of a log–log plot, or from two successive grids as
:math:`p = \log_{2}\left\lbrack \varepsilon(h)/\varepsilon(h/2) \right\rbrack`.

**Richardson extrapolation.** Knowing :math:`p = 4`, two calculations
with steps :math:`h` and :math:`h/2` are combined into an improved
estimate

.. math:: E_{R} = \frac{2^{4}E(h/2) - E(h)}{2^{4} - 1} = \frac{16\, E(h/2) - E(h)}{15},

which removes the leading :math:`h^{4}` error term.

**Other checks.** Orthogonality
:math:`\langle\psi_{i}|\psi_{j}\rangle = \delta_{ij}`, the virial
theorem (Problem 3) and flux conservation :math:`R + T = 1` (Problem 2).