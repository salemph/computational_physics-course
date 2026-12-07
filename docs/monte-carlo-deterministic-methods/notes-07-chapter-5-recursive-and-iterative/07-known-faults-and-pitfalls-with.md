# 5.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — stopping on the step size.** Shown in Table 5.2: a slow iteration’s step is tiny long before its error is. Always estimate $\rho$ and use $\delta\rho/(1 - \rho)$, or a residual.

**Pitfall 2 — a Wielandt shift below the eigenvalue.** If $k_{e} < k_{0}$, $A - F/k_{e}$ is indefinite and the iteration converges to the wrong mode or diverges. Keep $k_{e}$ above the current estimate and do not let $\delta$ shrink too fast.

**Pitfall 3 — GMRES restarts.** Restarting too often ($m$ small) can stall GMRES on problems with clustered eigenvalues near 1; increase $m$ or precondition (DSA).

**Pitfall 4 — “efficient-looking” Metropolis.** A high acceptance ratio feels safe but means tiny steps and huge $\tau_{int}$ (443 at 98% acceptance). Report $\tau_{int}$ or a blocking analysis, never just the acceptance.

**Key points to remember.** (1) An iteration converges like $\rho^{n}$; the number of iterations grows like $1/(1 - \rho)$. (2) Wielandt shifting cut 585 outer iterations to 28; GMRES cut 9005 sweeps to 414; DSA needs about 10 whatever $c$. (3) Never stop on a small *step* alone: estimate the remaining error as $\delta\rho/(1 - \rho)$ or use the residual. (4) For Markov chains report the integrated autocorrelation time $\tau_{int}$; a high acceptance ratio is not a sign of efficiency.
