# 6.5 (f) Summary of observed orders in these notes

| **Method**                          | **Quantity**      | **Theory**                  | **Observed**                                                     | **Chapter** |
|---------------|---------------|---------------|---------------|---------------|
| Monte Carlo (any estimator)         | RMS error vs $N$  | −1/2                        | −0.493                                                           | 1           |
| Diamond difference ($S_{N}$)        | $k$ vs $h$        | 2                           | 1.995–2.002                                                      | 2           |
| Gauss–Legendre $S_{N}$, vacuum slab | $k$ vs $N$        | algebraic                   | −2.10                                                            | 2           |
| Double-Gauss $S_{N}$                | $k$ vs $N$        | spectral-like               | $10^{- 2} \rightarrow 5 \times 10^{- 7}$ from $S_{4}$ to $S_{8}$ | 2           |
| Finite-volume diffusion             | $k$ vs $h$        | 2                           | 2.000                                                            | 2           |
| Collision probability (flat source) | $k$ vs $h$        | 2                           | ≈ 2                                                              | 2           |
| Finite differences, hydrogen        | $E_{n}$ vs $h$    | 2                           | 1.999                                                            | 2           |
| Numerov, hydrogen (series start)    | $E_{1}$ vs $h$    | 4                           | 3.997                                                            | App. B      |
| Numerov, naive start                | $E_{1}$ vs $h$    | \(4\)                       | 1.97                                                             | App. B      |
| Source iteration                    | error per sweep   | $\rho = c$                  | $\rho = c$ to 4 digits                                           | 2           |
| DSA                                 | error per sweep   | $\rho \leq 0.2247c$         | 0.079–0.197                                                      | 2           |
| Power iteration                     | error per outer   | DR                          | $\propto 1/(1 - DR)$ iterations                                  | 5           |
| Neumann series                      | $T_{n + 1}/T_{n}$ | $\rho\left( cP^{T} \right)$ | 0.704717 = 0.704717                                              | 3           |
| Deterministic slowing down          | $p$ vs $\Delta u$ | 2                           | converged to $10^{- 6}$                                          | 4           |

*Table 6.3 — Every convergence claim in the notes, theory against measurement.*
