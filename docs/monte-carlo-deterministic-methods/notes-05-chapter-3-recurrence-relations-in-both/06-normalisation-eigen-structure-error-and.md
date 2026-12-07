# 3.6 (f) Normalisation, eigen-structure, error and convergence

**The eigenvalue of the Neumann recurrence.** The ratio $T_{n + 1}/T_{n}$ at $n = 39$ is 0.704717, equal to the dominant eigenvalue of $cP^{T}$, $\rho = 0.704717$, computed independently by a dense eigen-solver. The series therefore converges geometrically with ratio 0.70; the tail after 40 collisions is $\approx T_{40}\rho/(1 - \rho) \approx 2 \times 10^{- 7}$. In an infinite medium $\rho = c$; leakage lowers it — the same spectral radius that governs source iteration.

**Error propagation in recurrences.** The figure below shows the relative error of $E_{n}(x)$ computed forward (solid) and backward from a value perturbed by $10^{- 10}$ (dashed). Forward is accurate to $10^{- 16}$ at all three arguments. Backward at $x = 0.5$ amplifies the $10^{- 10}$ start error to $10^{28}$ at $n = 1$; at $x = 20$ it is harmless ($< 10^{- 9}$), exactly as the multiplier $n/x$ predicts.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId131.png
:alt: Stability of the En recurrence: the direction of recursion decides the error.
:width: 80%
:align: center

Stability of the E_n recurrence: the direction of recursion decides the error.
```

**Normalisation.** In the Neumann comparison both columns are per incident neutron; the Monte Carlo tally of order $n$ is a Bernoulli score with variance $T_{n}\left( 1 - T_{n} \right)/N$, the error bars in the table.
