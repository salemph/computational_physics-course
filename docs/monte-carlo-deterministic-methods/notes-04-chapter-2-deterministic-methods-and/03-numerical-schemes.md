# 2.3 (c) Numerical schemes

-   $S_{N}$ **solver** — flowchart in Section 2.1: quadrature by Newton iteration on the recurrence (2.2); sweeps (2.8) in the direction of travel; reflective condition at $x = 0$ imposed by sweeping $\mu < 0$ first and reflecting the exiting flux; inner iterations to $10^{- 11}$, outer power iterations until $|\Delta k| < 10^{- 10}$; optional DSA with a cell-centred diffusion correction and Marshak boundaries (tridiagonal Thomas solve).
-   **Beam problems** use a *first-collision source*: the uncollided flux $e^{- \Sigma_{t}x}$ is computed analytically and only the collided flux is solved by $S_{N}$, so the delta-function in angle of the incident beam never meets the quadrature.
-   **Diffusion solver** — finite volumes in slab or sphere ($A_{i + 1/2} = r^{m}$, $V_{i} = \Delta\left( r^{m + 1} \right)/(m + 1)$), Marshak boundary, power iteration with a tridiagonal solve per outer; exact model eigenvalue from bisection on (2.5).
-   **Collision probability** (Python only, illustrative) — matrix (2.11) and a dense eigen-solve.
-   **Hydrogen** — matrix (2.13); eigenvalues by Sturm-sequence bisection, eigenvectors by inverse iteration (Fortran) or LAPACK’s tridiagonal solver (Python).

```{figure} /monte-carlo-deterministic-methods/_img/media-rId91.png
:alt: Finite-difference hydrogen eigen-solver (fdhydrogen.py / fdhydrogen.f90).
:width: 80%
:align: center

Finite-difference hydrogen eigen-solver (fd_hydrogen.py / fd_hydrogen.f90).
```
