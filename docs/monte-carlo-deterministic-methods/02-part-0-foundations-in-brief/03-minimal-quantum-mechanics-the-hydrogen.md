# 0.3 Minimal quantum mechanics: the hydrogen atom

The Schrödinger equation is an eigenvalue problem of the same mathematical type as the reactor $k$-problem: a self-adjoint operator, a discrete spectrum, orthogonal eigenfunctions. For hydrogen, separating $\psi_{nlm} = R_{nl}(r)Y_{l}^{m}(\theta,\varphi)$ and writing $u = rR$ gives the radial equation \[5, Sec. 4.2\] (atomic units)

$$- \frac{1}{2}u''(r) + \left\lbrack \frac{l(l + 1)}{2r^{2}} - \frac{1}{r} \right\rbrack u(r) = E\, u(r),\quad\quad u(0) = 0,\ u(\infty) = 0. \tag{0.4}$$

Its bound-state eigenvalues \[5, Eq. 4.70\] and normalised eigenfunctions are

$$E_{n} = - \frac{1}{2n^{2}}\ \text{hartree} = - \frac{13.6\ \text{eV}}{n^{2}},\quad\quad R_{nl}(r) = \sqrt{(\frac{2}{n})^{3}\frac{(n - l - 1)!}{2n\,(n + l)!}}\; e^{- r/n}(\frac{2r}{n})^{l}L_{n - l - 1}^{(2l + 1)}\left( \frac{2r}{n} \right), \tag{0.5}$$

with $L_{m}^{(\alpha)}$ the generalised Laguerre polynomials in the modern convention (DLMF 18.3, 18.5.12 \[9\]). *Caution:* Griffiths’ first edition \[5, Eqs. 4.86–4.88, Table 4.5\] uses the older convention $L_{q - p}^{p}(x) = ( - 1)^{p}\, q!\, L_{q - p}^{(p)}(x)$, which changes the normalisation constant; mixing the two conventions is a classic source of wrong normalisation factors. Equation (0.5) has been checked numerically against our finite-difference eigenvectors (Section 2.5). Their **generating function** (DLMF 18.12.13 \[9\])

$$\sum_{m = 0}^{\infty}L_{m}^{(\alpha)}(x)\, z^{m} = (1 - z)^{- \alpha - 1}\exp\left( \frac{- xz}{1 - z} \right),\quad\quad|z| < 1, \tag{0.6}$$

delivers the three-term recurrence used in our codes (DLMF 18.9.13), the orthogonality $\int_{0}^{\infty}x^{\alpha}e^{- x}L_{m}^{(\alpha)}L_{m\prime}^{(\alpha)}dx = \Gamma(m + \alpha + 1)\delta_{mm\prime}/m!$ (DLMF 18.3) and hence the normalisation in (0.5). Orthonormality of the radial functions, $\int_{0}^{\infty}u_{nl}u_{n\prime l}\, dr = \delta_{nn\prime}$ \[5, Eq. 4.90\], is the test we impose on every numerical eigenvector in Chapters 1 and 2.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId26.png
:alt: The Coulomb potential, the effective potential for l=1 and the first four bound levels of hydrogen.
:width: 80%
:align: center

The Coulomb potential, the effective potential for l=1 and the first four bound levels of hydrogen.
```

The hydrogen atom is used here as the *quantum* verification problem: Monte Carlo attacks it through the variational principle (Chapter 1) and deterministic methods through matrix eigenvalue problems (Chapter 2).

**Key points to remember.** (1) The transport equation is a balance: streaming + collisions = scattering + fission + source. (2) Fixed-source problems ask “how many neutrons arrive here?”; eigenvalue problems ask “is the system critical ($k = 1$)?”. (3) Monte Carlo approximates the *answer* by sampling; deterministic methods approximate the *equation* by discretising. (4) Hydrogen has exact eigenvalues $E_{n} = - 1/\left( 2n^{2} \right)$ and orthonormal eigenfunctions — a perfect check for any eigenvalue solver.
