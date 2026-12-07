# 2.5 (e) Verification

**Flux shape against the exact transport solution.** PUb-1-0-SL, $S_{32}$ double-Gauss, 1600 cells, scalar flux ratios $\phi(r)/\phi(0)$ against the exact values of Sood et al. \[7, problem 6; VERIFY table number\]:

| $r/r_{c}$          | **0.25**  | **0.50**  | **0.75**  | **1.00**  |
|--------------------|-----------|-----------|-----------|-----------|
| exact \[7\]        | 0.9701734 | 0.8810540 | 0.7318131 | 0.4902592 |
| $S_{32}$-DG (ours) | 0.9701733 | 0.8810543 | 0.7318105 | 0.4902579 |

*Table 2.2 — Agreement to 6–7 significant figures.*

**Eigenvalue — all methods on the four benchmarks.**

| **Problem** | **exact** | $S_{32}$**-DG, 1600 cells** | **CP, 400 regions** | **Monte Carlo (Table 1.1)** | **Diffusion, 800 cells** |
|------------|------------|------------|------------|------------|------------|
| PUb-1-0-SL  | 1         | 0.99999998                  | 0.9999979           | 0.99919(32)                 | 0.88912                  |
| PUb-1-0-SP  | 1         | —                           | —                   | 1.00042(37)                 | 0.94499                  |
| Ua-1-0-SL   | 1         | 1.00000006                  | 0.9999970           | 0.99976(35)                 | 0.90722                  |
| Ua-1-0-SP   | 1         | —                           | —                   | 1.00001(36)                 | 0.95192                  |

*Table 2.3 — Transport methods reproduce* $k = 1$*; diffusion theory is wrong by 5–11% in these small (1.5–5 mean-free-path) systems.* (Our $S_{N}$ code is slab-only; curvilinear $S_{N}$ requires the angular-redistribution term of \[1, Sec. 4-4\] and is set as Exercise 2.8.)

**Hydrogen** (FD, $R_{\max} = 60$, $N = 2000$, $h = 0.030$): $E_{1} = - 0.49988766$ (error $1.1 \times 10^{- 4}$), $E_{2} = - 0.12499298$, $E_{3} = - 0.05555417$; norms $1.0000000000$; largest off-diagonal overlap $6 \times 10^{- 14}$ (Fortran) and $7 \times 10^{- 17}$ (Python); $\parallel u_{n0} - u_{n0}^{exact} \parallel_{2} \approx 10^{- 4}$ for $n \leq 3$.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId96.png
:alt: Left: observed second-order convergence of the FD hydrogen eigenvalues; right: FD eigenfunctions against the exact Laguerre solutions (Eq. 0.5).
:width: 80%
:align: center

Left: observed second-order convergence of the FD hydrogen eigenvalues; right: FD eigenfunctions against the exact Laguerre solutions (Eq. 0.5).
```
