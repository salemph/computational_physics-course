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

+-----------------+------------------------------------------------------------------------------------+-------------------+-------------------------+
| **Method**      | **Angular representation**                                                         | **Strength**      | **Weakness**            |
+=================+====================================================================================+===================+=========================+
| Diffusion       | :math:`\psi \approx \frac{1}{4\pi}\left( \phi + 3\Omega \cdot \mathbf{J} \right)`, | cheap, smooth,    | wrong near boundaries,  |
| (:math:`P_{1}`) | Fick’s law :math:`\mathbf{J} = - D\nabla\phi`                                      | the workhorse of  | sources, voids, strong  |
|                 |                                                                                    | core design [3,   | absorbers; small        |
|                 |                                                                                    | Ch. 5]            | systems                 |
+-----------------+------------------------------------------------------------------------------------+-------------------+-------------------------+
| :math:`P_{N}`   | Legendre / spherical-harmonic expansion to order :math:`N` [1, Sec. 3-2]           | rotationally      | coupled equations,      |
| (spherical      |                                                                                    | invariant: no ray | oscillatory (Gibbs)     |
| harmonics)      |                                                                                    | effects           | solutions in voids      |
+-----------------+------------------------------------------------------------------------------------+-------------------+-------------------------+
| :math:`S_{N}`   | collocation at :math:`N` directions :math:`\mu_{n}` with weights :math:`w_{n}` [1, | simple sweeps,    | ray effects in 2-D/3-D, |
| (discrete       | Chs. 3–4]                                                                          | any order, the    | negative fluxes         |
| ordinates)      |                                                                                    | production method |                         |
|                 |                                                                                    | (PARTISN, Denovo, |                         |
|                 |                                                                                    | XSDRNPM)          |                         |
+-----------------+------------------------------------------------------------------------------------+-------------------+-------------------------+
| Integral        | angle integrated analytically, Eq. (0.3) [1, Ch. 5]                                | exact in angle    | dense                   |
| transport /     |                                                                                    | for flat sources; | :math:`N_{regions}^{2}` |
| collision       |                                                                                    | lattice-cell      | matrices;               |
| probabilities   |                                                                                    | codes             | geometry-specific       |
| (CP)            |                                                                                    |                   | kernels                 |
+-----------------+------------------------------------------------------------------------------------+-------------------+-------------------------+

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

.. figure:: media/image13.png
   :width: 4.08333in

   Logic of a discrete-ordinates :math:`k`-eigenvalue solver: outer    power iteration, inner source iteration, sweeps, optional DSA    (sn_slab.py / sn_slab.f90).

2.2 (b) Analytical schemes and derivations
------------------------------------------

2.2.1 Legendre expansion, :math:`\mathbf{P}_{\mathbf{N}}` and diffusion
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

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

.. math:: \text{slab: }\phi_{n} = cosB_{n}x,\quad\tan\left( B_{n}a \right) = \frac{1}{2DB_{n}};\quad\quad\text{sphere: }\phi_{n} = \frac{\sin B_{n}r}{r},\quad 1 - B_{n}R\cot B_{n}R = \frac{R}{2D};\quad\quad k_{n} = \frac{\nu\Sigma_{f}}{\Sigma_{a} + DB_{n}^{2}}.\quad\quad(2.5)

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

.. figure:: media/image14.png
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
:math:`\epsilon^{\mathcal{l}}(x) = \omega^{\mathcal{l}}e^{i\lambda\Sigma_{t}x}`.
One transport sweep multiplies it by [8, Sec. 2]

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

+-------------------------+----------+----------+----------+----------+
| .. math:: c             | **0.3**  | **0.5**  | **0.9**  | **0.99** |
+=========================+==========+==========+==========+==========+
| :math:`\nu_{0}`         | 1.002593 | 1.044382 | 1.903205 | 5.796729 |
| (transport)             |          |          |          |          |
+-------------------------+----------+----------+----------+----------+
| .. math:: 1/\nu_{0}     | 0.9974   | 0.9575   | 0.5254   | 0.17251  |
+-------------------------+----------+----------+----------+----------+
| diffusion               | 1.4491   | 1.2247   | 0.5477   | 0.17321  |
| :math:`\sqrt{3(1 - c)}` |          |          |          |          |
+-------------------------+----------+----------+----------+----------+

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

.. figure:: media/image15.png
   :width: 2.8in

   Finite-difference hydrogen eigen-solver (fd_hydrogen.py /    fd_hydrogen.f90).

.. _d-codes-python-3-and-fortran-90-1:

2.4 (d) Codes — Python 3 and Fortran 90
---------------------------------------

+---------------------+----------------+-----------------+---------------------------+
| **Program**         | **Python**     | **Fortran 90**  | **Cross-check**           |
+=====================+================+=================+===========================+
| :math:`S_{N}` slab: | sn_slab.py     | sn_slab.f90     | all printed digits equal  |
| ``keff``, ``beam``, |                |                 | (:math:`k` to 8 decimals, |
| ``fixed`` (SI/DSA)  |                |                 | flux ratios to 7 digits,  |
| modes; GL and       |                |                 | identical iteration       |
| double-Gauss        |                |                 | counts)                   |
+---------------------+----------------+-----------------+---------------------------+
| Diffusion           | diff1d.py      | diff1d.f90      | :math:`k` equal to 8      |
| slab/sphere         |                |                 | digits for all four       |
|                     |                |                 | benchmarks                |
+---------------------+----------------+-----------------+---------------------------+
| Hydrogen FD         | fd_hydrogen.py | fd_hydrogen.f90 | eigenvalues and norms     |
|                     |                |                 | equal to 8–10 digits;     |
|                     |                |                 | orthogonality             |
|                     |                |                 | :math:`< 10^{- 13}` in    |
|                     |                |                 | both                      |
+---------------------+----------------+-----------------+---------------------------+
| Numerov (Appendix   | numerov_h.py   | numerov_h.f90   | eigenvalues equal to 10   |
| B)                  |                |                 | digits                    |
+---------------------+----------------+-----------------+---------------------------+
| Collision           | cp_slab.py     | —               | against :math:`S_{N}` and |
| probability         |                |                 | the exact :math:`k`       |
+---------------------+----------------+-----------------+---------------------------+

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
| .. math:: r/r_{c} | **0.25**  | **0.50**  | **0.75**  | **1.00**  |
+===================+===========+===========+===========+===========+
| exact [7]         | 0.9701734 | 0.8810540 | 0.7318131 | 0.4902592 |
+-------------------+-----------+-----------+-----------+-----------+
| :math:`S_{32}`-DG | 0.9701733 | 0.8810543 | 0.7318105 | 0.4902579 |
| (ours)            |           |           |           |           |
+-------------------+-----------+-----------+-----------+-----------+

*Table 2.2 — Agreement to 6–7 significant figures.*

**Eigenvalue — all methods on the four benchmarks.**

+-------------+-----------+------------------------+-----------+----------------+--------------+
| **Problem** | **exact** | :math:`S_{32}`\ **-DG, | **CP, 400 | **Monte Carlo  | **Diffusion, |
|             |           | 1600 cells**           | regions** | (Table 1.1)**  | 800 cells**  |
+=============+===========+========================+===========+================+==============+
| PUb-1-0-SL  | 1         | 0.99999998             | 0.9999979 | 0.99919(32)    | 0.88912      |
+-------------+-----------+------------------------+-----------+----------------+--------------+
| PUb-1-0-SP  | 1         | —                      | —         | 1.00042(37)    | 0.94499      |
+-------------+-----------+------------------------+-----------+----------------+--------------+
| Ua-1-0-SL   | 1         | 1.00000006             | 0.9999970 | 0.99976(35)    | 0.90722      |
+-------------+-----------+------------------------+-----------+----------------+--------------+
| Ua-1-0-SP   | 1         | —                      | —         | 1.00001(36)    | 0.95192      |
+-------------+-----------+------------------------+-----------+----------------+--------------+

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

.. figure:: media/image16.png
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

.. figure:: media/image17.png
   :width: 5.36667in

   Left: second-order convergence of the finite-volume diffusion    eigenvalue to the exact diffusion eigenvalue; right: the first three    diffusion eigenfunctions of a large Ua slab.

**Angular convergence.** With Gauss–Legendre quadrature the :math:`k`
error of PUb-1-0-SL falls only as :math:`N^{- 2.10}` — the
vacuum-boundary discontinuity at :math:`\mu = 0`. Double-Gauss
quadrature reaches :math:`5 \times 10^{- 7}` at :math:`S_{8}` and
:math:`2 \times 10^{- 8}` at :math:`S_{16}`, below which the spatial
error of 1600 cells dominates. Gauss–Legendre :math:`S_{128}` is less
accurate than double-Gauss :math:`S_{16}`.

.. figure:: media/image18.png
   :width: 3.61667in

   Angular convergence: full-range versus half-range (double-Gauss)    quadrature.

**Spatial convergence.** For Ua-1-0-SL with :math:`S_{16}` double-Gauss,
the observed order from three successive meshes,
:math:`p = \log_{2}\frac{k_{h} - k_{h/2}}{k_{h/2} - k_{h/4}}`, is
**1.995, 2.000, 2.000, 1.999, 2.002** for :math:`h` from 0.57 to 0.009
cm, against the theoretical order 2 of diamond difference. Richardson
extrapolation gives :math:`k = 1.00000075`; the remaining
:math:`7.5 \times 10^{- 7}` is the angular error of :math:`S_{16}`.

.. figure:: media/image19.png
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

.. figure:: media/image20.png
   :width: 5.36667in

   Source iteration and DSA: measured spectral radii and iteration    counts against Fourier theory, Eqs. (2.9)–(2.10).

**Error estimate for an iteration.** If successive iterates differ by
:math:`\delta^{\mathcal{l}}` and the spectral radius is :math:`\rho`,
the remaining error is about
:math:`\delta^{\mathcal{l}}\rho/(1 - \rho)`. At :math:`c = 0.999` a
stopping test :math:`\delta < 10^{- 8}` leaves an error of
:math:`\approx 10^{- 5}` — false convergence, unless :math:`\rho` is
monitored.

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

.. figure:: media/image21.png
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

.. figure:: media/image22.png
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

+------------------+-----------------+-----------------+-----------------+-----------------+
| :math:`R_{\max}` | .. math:: E_{1} | .. math:: E_{2} | .. math:: E_{3} | .. math:: E_{4} |
| **(bohr)**       |                 |                 |                 |                 |
+==================+=================+=================+=================+=================+
| 10               | −0.49995        | −0.11280        | +0.0914         | +0.4051         |
+------------------+-----------------+-----------------+-----------------+-----------------+
| 20               | −0.49995        | −0.124984       | −0.049917       | +0.016713       |
+------------------+-----------------+-----------------+-----------------+-----------------+
| 40               | −0.49995        | −0.124997       | −0.055554       | −0.030552       |
+------------------+-----------------+-----------------+-----------------+-----------------+
| 80               | −0.49995        | −0.124997       | −0.0555549      | −0.0312498      |
+------------------+-----------------+-----------------+-----------------+-----------------+
| exact            | −0.5            | −0.125          | −0.0555556      | −0.03125        |
+------------------+-----------------+-----------------+-----------------+-----------------+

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
