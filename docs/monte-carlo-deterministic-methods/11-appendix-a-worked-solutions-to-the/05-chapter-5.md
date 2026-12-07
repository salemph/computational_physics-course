# Chapter 5

**5.1 Wielandt dominance ratio.** $1/k_{0} = 0.445817$, $1/k_{1} = 1/\left( 0.976k_{0} \right) = 0.456780$, $1/k_{e} = 1/\left( k_{0} + 0.05 \right) = 0.436097$: ${DR}_{W} = (0.445817 - 0.436097)/(0.456780 - 0.436097) = 0.470$. A factor $10^{- 10}$ needs $\ln 10^{- 10}/\ln 0.470 \approx 30$ iterations — Table 5.1 shows 28 (the shift tightens as $k^{(n)}$ converges). Plain power iteration: $\ln 10^{- 10}/\ln 0.976 \approx 948$, against 585 measured, because the stopping test is on $|\Delta k|$, and $k$ — a ratio of integrals — converges faster than the source shape (Section 1.1.4), so the test is met before the source error has fallen by $10^{- 10}$.

*Program:* `exercises/ex5_1.py` (self-contained; `python3 ex5_1.py`).

```{runcode} python
:file: mc/code/exercises/ex5_1.py
```

**5.2 GMRES properties.** With $m = 1$, $\phi_{1} = \phi_{0} + y\, r_{0}$ and the residual $r_{0} - yAr_{0}$ is minimised over $y$: the least-squares solution of a one-dimensional problem. In general GMRES minimises over $\mathcal{K}_{m}$, i.e. over all polynomials $p_{m}$ with $p_{m}(0) = 1$: $\parallel r_{m} \parallel = \min \parallel p_{m}(A)r_{0} \parallel$. If $A = I - K$ is diagonalisable with $d$ distinct eigenvalues $\lambda_{i}$, the polynomial $p(z) = \prod_{i}^{}\left( 1 - z/\lambda_{i} \right)$ of degree $d$ annihilates $r_{0}$, so (in exact arithmetic) GMRES terminates in at most $d$ iterations.

*Program:* `exercises/ex5_2.py` (self-contained; `python3 ex5_2.py`).

```{runcode} python
:file: mc/code/exercises/ex5_2.py
```

**5.3 AR(1) autocorrelation time.** $\rho(t) = \lambda^{t}$, so $\tau_{int} = \frac{1}{2} + \sum_{t \geq 1}^{}\lambda^{t} = \frac{1}{2} + \frac{\lambda}{1 - \lambda} = \frac{1 + \lambda}{2(1 - \lambda)}$. Blocks of length $B \gg \tau_{int}$ are nearly independent, and the blocked variance of the mean tends to $2\tau_{int}\operatorname{Var}/N$: the plateau height relative to the naive error is $\sqrt{2\tau_{int}}$. At $\delta = 1$, $\sqrt{2 \times 10.2} = 4.5$, matching $1.30 \times 10^{- 3}/2.9 \times 10^{- 4}$.

*Program:* `exercises/ex5_3.py` (self-contained; `python3 ex5_3.py`).

```{runcode} python
:file: mc/code/exercises/ex5_3.py
```

**5.4 DSA iteration count independent of** $c$**.** By Eq. (2.10) $\rho_{DSA} \leq 0.2247c < 0.23$ for all $c \leq 1$, so the error falls by at least a factor 4.4 per iteration; $10^{- 8}$ needs at most $\ln 10^{- 8}/\ln 0.23 \approx 13$ iterations whatever $c$ — 10 measured, because the finite slab damps the worst Fourier modes.

*Program:* `exercises/ex5_4.py` (self-contained; `python3 ex5_4.py`).

```{runcode} python
:file: mc/code/exercises/ex5_4.py
```
