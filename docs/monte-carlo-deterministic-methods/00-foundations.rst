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

+--------------+---------------------------------+-----------------------------------+
|              | **Deterministic**               | **Monte Carlo**                   |
+==============+=================================+===================================+
| What is      | the *equation*: phase space is  | nothing in the equation; the      |
| approximated | discretised (energy groups,     | *answer* is a sample mean         |
|              | angles, mesh)                   |                                   |
+--------------+---------------------------------+-----------------------------------+
| Error        | discretisation (truncation)     | statistical,                      |
|              | error,                          | :math:`\sigma \propto N^{- 1/2}`, |
|              | :math:`O\left( h^{p} \right)`,  | plus data/model error             |
|              | :math:`O\left( N^{- q} \right)` |                                   |
+--------------+---------------------------------+-----------------------------------+
| Output       | the whole solution :math:`\psi` | only the quantities that are      |
|              | everywhere                      | tallied                           |
+--------------+---------------------------------+-----------------------------------+
| Geometry     | mesh-bound                      | exact (combinatorial / CSG)       |
+--------------+---------------------------------+-----------------------------------+
| Typical      | ray effects, negative fluxes,   | undersampling, unconverged        |
| failure      | false convergence               | source, correlated errors         |
+--------------+---------------------------------+-----------------------------------+

Both families need the same nuclear data; both need verification against
problems with known answers. The one-group benchmarks of Sood, Forster
and Parsons [7] give *exact* transport answers and are used throughout.

.. figure:: media/image1.png
   :width: 5.13333in

   What each family discretises: a deterministic method fixes a mesh and    a set of directions; Monte Carlo samples positions and directions at    random.     0.3 Minimal quantum mechanics: the hydrogen atom ------------------------------------------------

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

.. figure:: media/image2.png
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