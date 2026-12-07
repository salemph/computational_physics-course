# 6.6 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — convergence to the wrong answer.** Finite-volume diffusion converges with perfect order 2 to $k = 0.9072$ for a slab whose true $k$ is 1 (Chapter 2). Convergence verifies the *solution of the equations*, never the *equations themselves* (validation).

**Pitfall 2 — “converged” because unstable schemes have not yet been refined.** Table 6.1, explicit Euler: two coarse meshes give −7 and +9; a student who compares them concludes nothing converges, but one who compares 4 and 8 cells sees 1.0 and 0.0 and may believe the answer is 0.

**Pitfall 3 — a zero result with zero error.** Table 6.2, last row: most replicas report $0 \pm 0$. A tally with no scores is not a measurement of zero; it is the absence of a measurement.

**Pitfall 4 — false iterative convergence.** Chapter 5: a step of $10^{- 8}$ hid an error of $7 \times 10^{- 3}$.

**Pitfall 5 — correlated samples.** Chapter 1: local tallies in a high-DR system have error bars 7.8 times too small; coverage would be far below 68%.

**Key points to remember.** (1) Lax: consistency + stability = convergence; an unstable scheme can give −7 and +9 for an answer of 0.0003. (2) Measure the observed order and use Richardson/GCI to estimate discretisation error. (3) Monte Carlo error bars are honest for well-sampled tallies (68%/95% coverage) and dishonest for rare events (10% coverage) — check $R$, VOV and the number of non-zero scores. (4) Converging is not validating: a converged diffusion answer can be 9% wrong.
