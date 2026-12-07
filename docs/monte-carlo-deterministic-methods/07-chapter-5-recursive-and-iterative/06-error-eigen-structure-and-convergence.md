# 5.6 (f) Error, eigen-structure and convergence

**Iteration error from the spectral radius.** At $c = 0.999$, SI stopped when successive iterates differed by $10^{- 8}$ relative, but its answer differs from GMRES by $6.6 \times 10^{- 3}$ — exactly the predicted $\delta\rho/(1 - \rho) = 10^{- 8} \times 875.9 \times 0.999/0.001 \approx 8.8 \times 10^{- 3}$. The GMRES residual criterion bounds the true error because it measures $b - (I - K)\phi$, not the step size.

**Autocorrelation time against step size.** For the VMC chain the integrated autocorrelation time is minimal, $\tau_{int} \approx 6$, at $\delta \approx 2$ bohr with acceptance 0.61; too small steps ($\delta = 0.1$: acceptance 0.98) give $\tau_{int} = 443$, too large ($\delta = 8$: acceptance 0.12) give 67. The commonly quoted target “acceptance ≈ 0.5” is near the optimum here.

| $\delta$ **(bohr)** | **0.1** | **0.2** | **0.5** | **1** | **2** | **3** | **4** | **6** | **8** |
|--------|--------|--------|--------|--------|--------|--------|--------|--------|--------|
| acceptance          | 0.98    | 0.96    | 0.89    | 0.79  | 0.61  | 0.46  | 0.35  | 0.20  | 0.12  |
| $\tau_{int}$        | 443     | 182     | 26.8    | 10.6  | 6.1   | 7.3   | 10.8  | 33.8  | 67.2  |

```{figure} /monte-carlo-deterministic-methods/_img/media-rId175.png
:alt: Integrated autocorrelation time of the Metropolis chain against step size (labels: acceptance ratio).
:width: 80%
:align: center

Integrated autocorrelation time of the Metropolis chain against step size (labels: acceptance ratio).
```

At $\delta = 1$, $N = 10^{5}$: naive error $2.9 \times 10^{- 4}$, $\tau_{int} = 10.2$, $N_{eff} = 4882$, corrected error $1.30 \times 10^{- 3}$ — consistent with the blocking plateau of Chapter 1.
