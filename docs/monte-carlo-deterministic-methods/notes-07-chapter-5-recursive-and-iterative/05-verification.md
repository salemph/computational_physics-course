# 5.5 (e) Verification

**Same eigenvalue, fewer iterations.** Wielandt and power iteration converge to the same $k$ (to $4 \times 10^{- 10}$):

| **half-thickness** $a$ **(cm)** | **dominance ratio** $k_{1}/k_{0}$ | **power iterations** | **Wielandt iterations** | $k$          |
|---------------|---------------|---------------|---------------|---------------|
| 10                              | 0.393                             | 24                   | 8                       | 1.8389304039 |
| 30                              | 0.804                             | 86                   | 10                      | 2.1816218179 |
| 100                             | 0.976                             | 585                  | 28                      | 2.2430706374 |

*Table 5.1 — Wielandt shift (*$k_{e} = k^{(n)} + 0.05$*) against power iteration.* The power-iteration count grows like $1/(1 - DR)$; the Wielandt count hardly changes.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId171.png
:alt: Convergence history for a=100 cm: power iteration against Wielandt shift.
:width: 80%
:align: center

Convergence history for a=100 cm: power iteration against Wielandt shift.
```

**Within-group solvers** ($S_{8}$, 100 mfp, 1000 cells, uniform source):

| $c$   | **SI sweeps** | $\phi_{mid}$ **(SI)** | **GMRES(20) sweeps** | $\phi_{mid}$ **(GMRES)** | **DSA iterations** |
|------------|------------|------------|------------|------------|------------|
| 0.9   | 154           | 9.999999              | 30                   | 10.000000                | 10                 |
| 0.99  | 1356          | 99.968146             | 100                  | 99.968241                | 10                 |
| 0.999 | 9005          | 875.920088            | 414                  | 875.926700               | 10                 |

*Table 5.2 — Source iteration, GMRES and DSA.* At the slab centre the infinite-medium value $\phi = 1/(1 - c)$ is reached for $c = 0.9$ (10.0). GMRES needs 5–22 times fewer sweeps than SI; DSA, which adds a diffusion solve per sweep, is the fastest — and the two accelerations can be combined (DSA-preconditioned GMRES).
