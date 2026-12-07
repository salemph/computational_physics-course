# 2.6 (f) Normalisation, orthogonality, eigen-structure, error and convergence

**Normalisation.** In a $k$-problem the eigenfunction is defined up to a constant; our codes normalise the power iteration by the total fission source and report shapes as $\phi(r)/\phi(0)$. In the hydrogen problem the discrete eigenvectors are normalised to $h\sum u_{i}^{2} = 1$, the trapezoidal image of $\int u^{2}dr = 1$.

**Orthogonality.** The discrete diffusion operator in slab geometry is symmetric, so its eigenvectors are orthogonal; the hydrogen matrix (2.13) is symmetric, and we measure $\max_{i \neq j}\left| \langle u_{i} \right|u_{j}\rangle| = 6 \times 10^{- 14}$. The transport operator is *not* self-adjoint: its eigenfunctions are orthogonal only to the eigenfunctions of the adjoint operator, the bi-orthogonality that underlies perturbation theory \[1, Sec. 1-6\].

**Eigen-spectrum and dominance ratio.** For a Ua slab six times the critical half-thickness the first three diffusion eigenvalues are $k_{0} = 2.0705$, $k_{1} = 1.2562$, $k_{2} = 0.6937$ (dominance ratio 0.607), with eigenfunctions $\cos B_{n}x$ (figure below). For the critical Ua slab itself the collision-probability spectrum gives $k_{1}/k_{0} = 0.412$: the power iteration gains a factor 2.4 per outer iteration.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId100.png
:alt: Left: second-order convergence of the finite-volume diffusion eigenvalue to the exact diffusion eigenvalue; right: the first three diffusion eigenfunctions of a large Ua slab.
:width: 80%
:align: center

Left: second-order convergence of the finite-volume diffusion eigenvalue to the exact diffusion eigenvalue; right: the first three diffusion eigenfunctions of a large Ua slab.
```

**Angular convergence.** With Gauss–Legendre quadrature the $k$ error of PUb-1-0-SL falls only as $N^{- 2.10}$ — the vacuum-boundary discontinuity at $\mu = 0$. Double-Gauss quadrature reaches $5 \times 10^{- 7}$ at $S_{8}$ and $2 \times 10^{- 8}$ at $S_{16}$, below which the spatial error of 1600 cells dominates. Gauss–Legendre $S_{128}$ is less accurate than double-Gauss $S_{16}$.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId103.png
:alt: Angular convergence: full-range versus half-range (double-Gauss) quadrature.
:width: 80%
:align: center

Angular convergence: full-range versus half-range (double-Gauss) quadrature.
```

**Spatial convergence.** For Ua-1-0-SL with $S_{16}$ double-Gauss, the observed order from three successive meshes, $p = \log_{2}\frac{k_{h} - k_{h/2}}{k_{h/2} - k_{h/4}}$, is **1.995, 2.000, 2.000, 1.999, 2.002** for $h$ from 0.57 to 0.009 cm, against the theoretical order 2 of diamond difference. Richardson extrapolation gives $k = 1.00000075$; the remaining $7.5 \times 10^{- 7}$ is the angular error of $S_{16}$.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId106.png
:alt: Spatial convergence of diamond difference: observed order 2.00.
:width: 80%
:align: center

Spatial convergence of diamond difference: observed order 2.00.
```

**Diffusion** converges as $h^{- 2.000}$ to its own exact eigenvalue (0.9072213 for Ua-1-0-SL, $B = 0.336947$ cm$^{- 1}$). The convergence is to the *wrong* answer, 9% below the transport value: a perfect illustration of **verification** (solving the equations right) against **validation** (solving the right equations).

**Hydrogen** finite differences converge with observed order **1.999** (theory 2); Numerov with **3.997** (theory 4, Appendix B).

**Iterative convergence: theory against measurement.** For a 200 mean-free-path slab ($S_{8}$, $\Delta x = 0.1$ mfp) the measured spectral radius of source iteration equals $c$ to four digits (0.5000, 0.8000, …, 0.9989), as predicted by Eq. (2.9). With DSA the measured radii (0.079, 0.141, 0.168, 0.181, 0.193, 0.197) lie slightly below the infinite-medium prediction of Eq. (2.10) — finite slab and vacuum boundaries damp the worst modes — and the iteration count drops from 10 876 to 10 at $c = 0.999$.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId109.png
:alt: Source iteration and DSA: measured spectral radii and iteration counts against Fourier theory, Eqs. (2.9)–(2.10).
:width: 80%
:align: center

Source iteration and DSA: measured spectral radii and iteration counts against Fourier theory, Eqs. (2.9)–(2.10).
```

**Error estimate for an iteration.** If successive iterates differ by $\delta^{\ell}$ and the spectral radius is $\rho$, the remaining error is about $\delta^{\ell}\rho/(1 - \rho)$. At $c = 0.999$ a stopping test $\delta < 10^{- 8}$ leaves an error of $\approx 10^{- 5}$ — false convergence, unless $\rho$ is monitored.
