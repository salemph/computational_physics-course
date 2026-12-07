# 3.2 (b) Analytical schemes

**Skip-ahead for the generator.** Because $x_{n} = g^{n}x_{0} \bmod 2^{48}$, the state $k$ steps ahead is

$$x_{n + k} = \left( g^{k} \bmod 2^{48} \right)\, x_{n} \bmod 2^{48},\quad\quad g^{k}\ \text{by repeated squaring:}\ g^{k} = \prod_{j:\, k_{j} = 1}^{}g^{2^{j}}, \tag{3.2}$$

which costs $O\left( \log_{2}k \right)$ multiplications. It gives every replica, batch or parallel process its own non-overlapping stream — the basis of reproducible parallel Monte Carlo.

**Stability of the** $E_{n}$ **recurrence.** From $E_{n + 1} = \left( e^{- x} - xE_{n} \right)/n$, a perturbation $\varepsilon_{n}$ propagates forward as $\varepsilon_{n + 1} = - \frac{x}{n}\varepsilon_{n}$ and backward ($E_{n} = \left( e^{- x} - nE_{n + 1} \right)/x$) as $\varepsilon_{n} = - \frac{n}{x}\varepsilon_{n + 1}$. Forward, errors are damped whenever $n > x$; backward, they are amplified by $\prod n/x$, which for $x = 0.5$ and $n$ from 30 down to 1 is $30!/{0.5}^{29} \approx 1.4 \times 10^{41}$ in the worst case. The rule — recur in the direction in which the error multiplier is below one — is the content of Gautschi’s theory of minimal solutions \[20\].

**Legendre series and the generating function.** The partial sums $\sum_{l \leq L}^{}P_{l}(\mu)t^{l}$ converge to $\left( 1 - 2\mu t + t^{2} \right)^{- 1/2}$ geometrically, like $t^{L}$ (for $|\mu| < 1$); comparing them with the closed form (2.1) is an independent check of the recurrence that does not need any tabulated value.

**Neumann recurrence and its eigenvalue.** By the Perron–Frobenius theorem the non-negative matrix $cP^{T}$ has a dominant eigenvalue $\rho$ with a positive eigenvector. For large $n$, $f_{n} \propto \rho^{n}$ and therefore

$$\frac{T_{n + 1}}{T_{n}}\  \rightarrow \ \rho\left( cP^{T} \right),\quad\quad\sum_{n > N}^{}T_{n} \approx T_{N}\frac{\rho}{1 - \rho}. \tag{3.3}$$

The ratio of successive collision orders is an *eigenvalue* of the recurrence, and $\rho < 1$ is the condition for the series — and for source iteration, which sums it — to converge (compare $\rho_{SI} = c$ in an infinite medium, Eq. 2.9).
