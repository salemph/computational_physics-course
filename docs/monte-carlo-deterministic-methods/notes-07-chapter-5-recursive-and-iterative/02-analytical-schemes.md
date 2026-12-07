# 5.2 (b) Analytical schemes

**Wielandt shift.** Starting from $A\phi = \frac{1}{k}F\phi$ and subtracting $\frac{1}{k_{e}}F\phi$ from both sides,

$$\left( A - \frac{1}{k_{e}}F \right)\phi = \left( \frac{1}{k} - \frac{1}{k_{e}} \right)F\phi. \tag{5.2}$$

Power iteration on (5.2) converges to the eigenvalue $\mu = 1/k - 1/k_{e}$ of smallest modulus of the shifted problem; its dominance ratio is

$${DR}_{W} = \frac{1/k_{0} - 1/k_{e}}{1/k_{1} - 1/k_{e}} \ll \frac{k_{1}}{k_{0}}\quad\text{when }k_{e} \gtrsim k_{0}. \tag{5.3}$$

The price is a shifted operator that becomes nearly singular as $k_{e} \rightarrow k_{0}$ (and indefinite if $k_{e} < k_{0}$): the inner solves get harder. Our code updates $k_{e} = k^{(n)} + \delta$ with $\delta = 0.05$, so ${DR}_{W}$ shrinks as $k^{(n)}$ converges. In Monte Carlo, Wielandt’s method generates part of the next generation within the current one and reduces the generation-to-generation correlation of Chapter 1 at the cost of longer histories.

**GMRES.** For $(I - K)\phi = b$ ($K$ = one transport sweep of the scattering source), GMRES($m$) builds an orthonormal basis $V_{m}$ of the Krylov space $\mathcal{K}_{m} = span\{ r_{0},(I - K)r_{0},\ldots\}$ by Arnoldi’s process, $\,(I - K)V_{m} = V_{m + 1}{\bar{H}}_{m}$, and chooses $\phi_{m} = \phi_{0} + V_{m}y$ minimising $\parallel b - (I - K)\phi_{m} \parallel_{2} = \parallel \beta e_{1} - {\bar{H}}_{m}y \parallel_{2}$, solved with Givens rotations \[21\]. Each iteration costs one sweep — exactly like source iteration — but the residual is minimised over the whole Krylov space rather than following the dominant eigenvector.
