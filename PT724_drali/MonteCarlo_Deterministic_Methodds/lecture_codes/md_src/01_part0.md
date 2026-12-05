# Part 0 — Foundations in brief

## 0.1 The linear Boltzmann transport equation

Neutrons do not interact with each other, so their population obeys a *linear* balance equation in the six-dimensional phase space of position $\mathbf r$, direction $\Omega$ and energy $E$. In steady state, with isotropic fission emission [1, Sec. 1-5]:

$$\Omega\cdot\nabla\psi(\mathbf r,\Omega,E)+\Sigma_t(\mathbf r,E)\,\psi=\int_0^\infty\!\!\int_{4\pi}\Sigma_s(\mathbf r,E'\!\to\!E,\Omega'\!\cdot\!\Omega)\,\psi(\mathbf r,\Omega',E')\,d\Omega'dE'+\frac{\chi(E)}{4\pi k}\int_0^\infty\nu\Sigma_f(\mathbf r,E')\phi(\mathbf r,E')\,dE'+\frac{S(\mathbf r,E)}{4\pi}\qquad(0.1)$$

The left side is loss by streaming and collision; the right side is gain by in-scattering, fission and an external source $S$. Two classes of problem follow:

* **Fixed-source problems** ($S\neq0$, no $1/k$): shielding, detector response, the Cf-252 problem of Chapter 3. In a subcritical medium the solution is unique.
* **Eigenvalue problems** ($S=0$): find the largest $k$ for which a non-negative solution exists. $k=1$ is criticality; the eigenfunction is the fundamental-mode flux (the Godiva problem).

With the vacuum boundary condition $\psi(\mathbf r_s,\Omega,E)=0$ for $\Omega\cdot\mathbf n<0$, Eq. (0.1) is well posed [1, Sec. 1-5]. The **adjoint** equation [1, Sec. 1-6] reverses the direction of streaming and scattering; its solution $\psi^\dagger$ is the *importance* of a neutron to a chosen response and is the key to perturbation theory and to the hybrid methods of Chapter 4 [13].

**One-group, one-dimensional form.** Integrating over energy with isotropic scattering, and restricting to a slab, gives the equation solved by most codes in these notes:

$$\mu\frac{\partial\psi(x,\mu)}{\partial x}+\Sigma_t\psi(x,\mu)=\frac12\Big[\Sigma_s\phi(x)+\frac{\nu\Sigma_f}{k}\phi(x)+S(x)\Big],\qquad \phi(x)=\int_{-1}^{1}\psi(x,\mu)\,d\mu.\qquad(0.2)$$

**Integral form.** Treating the right-hand side of (0.2) as a known emission density $q(x)$ and integrating along the characteristic gives the integral transport equation [1, Secs. 5-2 and 5-3]

$$\phi(x)=\int \tfrac12E_1\!\big(\Sigma_t|x-x'|\big)\,q(x')\,dx',\qquad E_n(z)=\int_1^\infty e^{-zt}t^{-n}dt\quad\text{(DLMF 8.19 [9])}.\qquad(0.3)$$

Equation (0.2) is the starting point of the discrete-ordinates, $P_N$ and finite-element methods; Eq. (0.3) is the starting point of the collision-probability method and — read as an expectation over random flights — of Monte Carlo.

## 0.2 The two ways to solve it

| | Deterministic | Monte Carlo |
|---|---|---|
| What is approximated | the *equation*: phase space is discretised (energy groups, angles, mesh) | nothing in the equation; the *answer* is a sample mean |
| Error | discretisation (truncation) error, $O(h^p)$, $O(N^{-q})$ | statistical, $\sigma\propto N^{-1/2}$, plus data/model error |
| Output | the whole solution $\psi$ everywhere | only the quantities that are tallied |
| Geometry | mesh-bound | exact (combinatorial / CSG) |
| Typical failure | ray effects, negative fluxes, false convergence | undersampling, unconverged source, correlated errors |

Both families need the same nuclear data; both need verification against problems with known answers. The one-group benchmarks of Sood, Forster and Parsons [7] give *exact* transport answers and are used throughout.

## 0.3 Minimal quantum mechanics: the hydrogen atom

The Schrödinger equation is an eigenvalue problem of the same mathematical type as the reactor $k$-problem: a self-adjoint operator, a discrete spectrum, orthogonal eigenfunctions. For hydrogen, separating $\psi_{nlm}=R_{nl}(r)Y_l^m(\theta,\varphi)$ and writing $u=rR$ gives the radial equation [5, Sec. 4.2] (atomic units)

$$-\frac12u''(r)+\Big[\frac{l(l+1)}{2r^2}-\frac1r\Big]u(r)=E\,u(r),\qquad u(0)=0,\ u(\infty)=0.\qquad(0.4)$$

Its bound-state eigenvalues [5, Eq. 4.70] and normalised eigenfunctions are

$$E_n=-\frac{1}{2n^2}\ \text{hartree}=-\frac{13.6\ \text{eV}}{n^2},\qquad R_{nl}(r)=\sqrt{\Big(\frac2n\Big)^3\frac{(n-l-1)!}{2n\,(n+l)!}}\;e^{-r/n}\Big(\frac{2r}{n}\Big)^{l}L^{(2l+1)}_{n-l-1}\!\Big(\frac{2r}{n}\Big),\qquad(0.5)$$

with $L^{(\alpha)}_m$ the generalised Laguerre polynomials in the modern convention (DLMF 18.3, 18.5.12 [9]). *Caution:* Griffiths' first edition [5, Eqs. 4.86–4.88, Table 4.5] uses the older convention $L^p_{q-p}(x)=(-1)^p\,q!\,L^{(p)}_{q-p}(x)$, which changes the normalisation constant; mixing the two conventions is a classic source of wrong normalisation factors. Equation (0.5) has been checked numerically against our finite-difference eigenvectors (Section 2.5). Their **generating function** (DLMF 18.12.13 [9])

$$\sum_{m=0}^\infty L^{(\alpha)}_m(x)\,z^m=(1-z)^{-\alpha-1}\exp\!\Big(\frac{-xz}{1-z}\Big),\qquad |z|<1,\qquad(0.6)$$

delivers the three-term recurrence used in our codes (DLMF 18.9.13), the orthogonality $\int_0^\infty x^\alpha e^{-x}L^{(\alpha)}_mL^{(\alpha)}_{m'}dx=\Gamma(m+\alpha+1)\delta_{mm'}/m!$ (DLMF 18.3) and hence the normalisation in (0.5). Orthonormality of the radial functions, $\int_0^\infty u_{nl}u_{n'l}\,dr=\delta_{nn'}$ [5, Eq. 4.90], is the test we impose on every numerical eigenvector in Chapters 1 and 2.

The hydrogen atom is used here as the *quantum* verification problem: Monte Carlo attacks it through the variational principle (Chapter 1) and deterministic methods through matrix eigenvalue problems (Chapter 2).

## References for Part 0 {-}

[1] Lewis & Miller, Secs. 1-5, 1-6, 5-2, 5-3. [5] Griffiths, Sec. 4.2, Eqs. 4.70, 4.86–4.88, 4.90, Table 4.5. [7] Sood, Forster & Parsons, Tables 5, 11. [9] NIST DLMF §§8.19, 18.3, 18.5, 18.9, 18.12. [13] Wagner & Haghighat. Full entries in the bibliography.

\newpage
