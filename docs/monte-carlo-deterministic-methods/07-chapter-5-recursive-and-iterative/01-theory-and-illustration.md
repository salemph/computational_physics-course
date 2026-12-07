# 5.1 (a) Theory and illustration

**Linear stationary iteration.** For $x^{(n + 1)} = Mx^{(n)} + b$ the error obeys $e^{(n + 1)} = Me^{(n)}$, so $\parallel e^{(n)} \parallel \sim \rho(M)^{n}$, with $\rho$ the spectral radius. The number of iterations to reduce the error by a factor $\epsilon$ is $\ln\epsilon/\ln\rho$ — for $\rho = 0.999$ and $\epsilon = 10^{- 8}$, about 18 400.

**Three accelerations, one idea.** Each replaces the slow eigen-components of $M$ by something that removes them:

| **Method**              | **Family**     | **What it does**                                                  | **Effect on the convergence rate**                                                                  |
|------------------|------------------|------------------|------------------|
| Wielandt shift          | det. (also MC) | iterate $\left( A - F/k_{e} \right)^{- 1}F$ instead of $A^{- 1}F$ | DR $= \frac{k_{1}}{k_{0}}\  \rightarrow \ \frac{1/k_{0} - 1/k_{e}}{1/k_{1} - 1/k_{e}}$              |
| DSA (Ch. 2)             | det.           | diffusion solve corrects the flat error modes                     | $\rho = c\  \rightarrow \ \rho \leq 0.2247c$ \[8\]                                                  |
| Krylov (GMRES)          | det.           | finds the best combination of $r,Kr,K^{2}r,\ldots$                | iterations $\sim \sqrt{\kappa}$-like instead of $1/(1 - \rho)$; no diffusion operator needed \[21\] |
| Optimal Metropolis step | MC             | balances acceptance against step length                           | minimises the integrated autocorrelation time $\tau_{int}$                                          |

```{figure} /monte-carlo-deterministic-methods/_img/media-rId164.png
:alt: Iteration schemes as recursions, and the convergence test that must accompany them.
:width: 80%
:align: center

Iteration schemes as recursions, and the convergence test that must accompany them.
```

**Markov chains as recursions.** The Metropolis walker of Chapter 1 is a recursion $\mathbf{r}^{(n + 1)} = \mathcal{M}\left( \mathbf{r}^{(n)},\xi_{n} \right)$ whose transition kernel $\mathcal{K}$ has the target $|\psi|^{2}$ as eigenfunction with eigenvalue 1. The second eigenvalue $\lambda_{2}$ of $\mathcal{K}$ sets the correlation between successive samples, $corr\left( E_{n},E_{n + t} \right) \sim \lambda_{2}^{t}$, and the **integrated autocorrelation time** \[24\]

$$\tau_{int} = \frac{1}{2} + \sum_{t = 1}^{\infty}\rho(t),\quad\quad\sigma^{2}\left( \bar{E} \right) = \frac{2\tau_{int}}{N}\operatorname{Var}(E),\quad\quad N_{eff} = \frac{N}{2\tau_{int}}, \tag{5.1}$$

measures how many steps make one independent sample. It is the Monte Carlo counterpart of $1/(1 - \rho)$ for a deterministic iteration, and it explains the blocking plateau of Chapter 1.
