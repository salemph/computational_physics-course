# 3.1 (a) Theory and illustration

**Linear recurrences and their solutions.** A first-order linear recurrence $y_{n + 1} = a_{n}y_{n} + b_{n}$ propagates an error $\varepsilon_{n}$ as $\varepsilon_{n + 1} = a_{n}\varepsilon_{n}$; it is stable if $\prod\left| a_{n} \right|$ stays bounded. A three-term recurrence $y_{n + 1} + a_{n}y_{n} + b_{n}y_{n - 1} = 0$ has two independent solutions. If one of them, $f_{n}$, satisfies $f_{n}/g_{n} \rightarrow 0$ for every other solution $g_{n}$, then $f_{n}$ is the **minimal** solution and $g_{n}$ **dominant**. Computing a minimal solution in the forward direction is unstable: any rounding error excites the dominant solution, which then swamps it. The cure is to recur in the direction in which the wanted solution dominates — Miller’s backward algorithm or a continued fraction \[20\].

**The recurrences used in these notes.**

| **Where**                                | **Recurrence**                                                                                                                | **Family** | **Stable direction**                                          |
|------------------|------------------|------------------|------------------|
| Random numbers (Ch. 1)                   | $x_{n + 1} = g\, x_{n} \bmod 2^{48}$                                                                                          | MC         | exact integer arithmetic; skip-ahead $x_{n + k} = g^{k}x_{n}$ |
| Collision series (Ch. 1, 3)              | collision density $f_{n + 1} = c\, P^{T}f_{n}$ (Neumann series)                                                               | MC & det.  | converges if $\rho\left( cP^{T} \right) < 1$                  |
| Power iteration (Chs. 1, 2, 5)           | $S^{(g + 1)} = \frac{1}{k}FL^{- 1}S^{(g)}$                                                                                    | MC & det.  | converges at rate DR                                          |
| Diamond-difference sweep (Ch. 2)         | $\psi_{i + 1/2} = \frac{1 - \tau/2\mu}{1 + \tau/2\mu}\psi_{i - 1/2} + \ldots$                                                 | det.       | always bounded; oscillates if $\tau > 2\mu$                   |
| Legendre polynomials (Ch. 2)             | $(l + 1)P_{l + 1} = (2l + 1)\mu P_{l} - lP_{l - 1}$ (DLMF 18.9.1)                                                             | det.       | forward, for $\mu \in \lbrack - 1,1\rbrack$                   |
| Laguerre polynomials (hydrogen)          | DLMF 18.9.13                                                                                                                  | det.       | forward                                                       |
| Exponential integrals (CP, Ch. 2)        | $E_{n + 1}(x) = \frac{1}{n}\left\lbrack e^{- x} - xE_{n}(x) \right\rbrack$ (DLMF 8.19.12)                                     | det.       | forward; backward unstable for $n > x$                        |
| Thomas algorithm, Sturm sequence (Ch. 2) | $c\prime_{i} = c_{i}/\left( b_{i} - a_{i}c\prime_{i - 1} \right)$; $q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}$ | det.       | stable for diagonally dominant / symmetric matrices           |
| Numerov (App. B)                         | three-term recurrence for $u_{i + 1}$                                                                                         | det.       | outward for growing, inward for decaying solutions            |
| Slowing down in energy (Ch. 4)           | $F_{i}$ from $F_{k < i}$                                                                                                      | det.       | marching downward in energy                                   |

**The Neumann series: the recurrence that connects the two families.** Write the emission density after the $n$-th collision as $e_{n}$. Between collisions, neutrons stream and collide; with the collision-probability matrix $P$ of Chapter 2 \[1, Sec. 5-3\],

$$f_{n + 1} = c\, P^{T}f_{n},\quad\quad T_{n} = \sum_{i}^{}c\, f_{n,i}\, P_{i \rightarrow R},\quad\quad\phi = \sum_{n = 0}^{\infty}\phi_{n}. \tag{3.1}$$

Monte Carlo samples the terms of this series one history at a time — a neutron that has made $n$ collisions contributes to term $n$ — while the deterministic method sums the same terms by matrix–vector recurrence. Counting the collisions of each transmitted Monte Carlo neutron gives the individual terms $T_{n}$ and allows a term-by-term comparison of the two families (Section 3.5).
