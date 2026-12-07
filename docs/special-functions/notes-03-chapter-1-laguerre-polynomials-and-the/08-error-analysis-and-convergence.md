# 1.8 Error analysis and convergence

```{figure} /special-functions/_img/python-ch1_partA_errors.png
:alt: (a) L30^(1): the explicit sum loses all accuracy for xgtrsim 15, the recurrence stays at round-off level. (b) Gauss–Laguerre quadrature: exponential convergence for the entire func
:width: 100%
:align: center

(a) $L_{30}^{(1)}$: the explicit sum loses all accuracy for $x\gtrsim 15$, the recurrence stays at round-off level. (b) Gauss–Laguerre quadrature: exponential convergence for the entire function $\cos x$, slower for $1/(1+x)$ (pole at $x=-1$), and only algebraic ($\propto n^{-1.5}$) for $\sqrt x$, whose derivative is singular at the end point [23].
```

**Discretisation error and the start (Part B).**

| h | 1s naive | 1s Frobenius | 2p naive | 2p Frobenius | 3d naive | 3d Frobenius |
|---:|---:|---:|---:|---:|---:|---:|
| 0.08 | 1.96e-03 | 3.73e-07 | 1.52e-06 | 6.63e-09 | 1.17e-10 | 1.17e-10 |
| 0.04 | 5.11e-04 | 2.37e-08 | 1.92e-07 | 4.15e-10 | 7.34e-12 | 7.34e-12 |
| 0.02 | 1.31e-04 | 1.47e-09 | 2.42e-08 | 2.59e-11 | 3.97e-13 | 3.87e-13 |
| 0.01 | 3.30e-05 | 9.25e-11 | 3.03e-09 | 1.47e-12 | 2.06e-13 | 1.85e-13 |
| 0.005 | 8.29e-06 | 5.23e-12 | 3.80e-10 | 1.60e-13 | 4.17e-13 | 5.28e-13 |
| **order** | **1.97** | **4.02** | **2.99** | **4.00** | 3.99 | 3.99 |

```{figure} /special-functions/_img/python-ch1_convergence.png
:alt: Hydrogen: convergence of the energy for the naive and the Frobenius start.
:width: 72%
:align: center

Hydrogen: convergence of the energy for the naive and the Frobenius start.
```

Interpretation (Part 0): $u$ is analytic, so the stencil itself is fine; but the naive start sets $c_0u_0 = 0$ although $\lim_{r\to0}k^2u = 2Zu'(0)\neq 0$ for $l=0$ and $=-l(l+1)\,u''(0)/2 \ne 0$ for $l=1$. The resulting defect excites the irregular solution with relative amplitude $h^{2l+1}\times\delta$, giving order 2 for s states and 3 for p states. For $l\ge2$ the limit vanishes and the naive start is harmless. With the Frobenius start the order is 4 for all $l$, until the round-off floor ($\sim2\times10^{-13}$) is reached.

**Richardson extrapolation** [24] (2p): $E(0.04) = -0.124999999585$, $E(0.02) = -0.124999999974$, $E_R = -0.125000000000$ (error $8\times10^{-15}$).

**Box truncation** ($3s$, $h=0.01$): replacing $u(\infty)=0$ by $u(R)=0$ gives $|\Delta E| = 9.6\times10^{-4}$ ($R=25$), $1.3\times10^{-6}$ ($R=40$), $3.3\times10^{-11}$ ($R=60$), $2\times10^{-13}$ ($R\ge80$). The decay is $\propto R^{2n}e^{-2R/n}$, which motivates the choice $R = 40n$.
