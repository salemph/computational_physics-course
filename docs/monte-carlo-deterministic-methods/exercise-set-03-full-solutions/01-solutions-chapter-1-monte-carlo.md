# Solutions, Chapter 1 — Monte Carlo

**S1.1 — Sampling by inversion.** If $F$ is the cumulative distribution, $F(x) = \xi$ gives $x$ with density $F\prime$.

-   *Sphere:* the fraction of volume inside $r$ is $F(r) = r^{3}/R^{3}$. Setting $r^{3}/R^{3} = \xi$ gives $r = R\xi^{1/3}$.
-   *Flight:* the probability of no collision over $s$ is $e^{- \Sigma_{t}s}$, so $F(s) = 1 - e^{- \Sigma_{t}s} = \xi\prime$ and $s = - \ln(1 - \xi\prime)/\Sigma_{t}$. Since $1 - \xi\prime$ is also uniform on (0,1), $s = - \ln\xi/\Sigma_{t}$.
-   *Direction:* area on the unit sphere is $d\mu\, d\varphi$, uniform in $\mu \in \lbrack - 1,1\rbrack$ and $\varphi \in \lbrack 0,2\pi)$. So $\mu = 2\xi_{1} - 1$, $\varphi = 2\pi\xi_{2}$, $\Omega = \left( \sqrt{1 - \mu^{2}}\cos\varphi,\sqrt{1 - \mu^{2}}\sin\varphi,\mu \right)$.

**S1.2 — Error of a Bernoulli score.** Each history scores 1 with probability $p$, else 0. Mean $p$, variance $p(1 - p)$, so

$$\sigma_{\bar{p}} = \sqrt{\frac{p(1 - p)}{N}},\quad\quad R = \frac{\sigma_{\bar{p}}}{p} = \sqrt{\frac{1 - p}{Np}},\quad\quad N = \frac{1 - p}{pR^{2}}.$$

With $R = 0.01$: $T = 2$, $p = 0.1353$: $N = 6.4 \times 10^{4}$. $T = 5$, $p = 6.74 \times 10^{- 3}$: $N = 1.5 \times 10^{6}$. $T = 10$, $p = 4.54 \times 10^{- 5}$: $N = 2.2 \times 10^{8}$. Each extra mean free path multiplies the cost by $e \approx 2.7$: the deep-penetration problem.

**S1.3 — Implicit capture is unbiased.** *Collision:* analog play keeps weight $w$ with probability $c$ and 0 otherwise, so the expected outgoing weight is $cw$. Implicit capture always continues with weight $cw$ — the same expectation. *Roulette:* a particle of weight $w < w_{low}$ survives with probability $w/w_{s}$ at weight $w_{s}$, so the expected weight is $w_{s} \cdot w/w_{s} = w$. Every tally is a sum of weights times scores, so its expectation is unchanged at every step: unbiased. The variance falls because the absorption coin-flip is removed. *Pure absorber:* $c = 0$, so the weight becomes 0 at the first collision — exactly analog capture. Nothing changes and the FOM is the same.

**S1.4 — Variational Monte Carlo.** (a) For a function of $r$, $\nabla^{2}f = \frac{1}{r^{2}}\frac{d}{dr}\left( r^{2}f\prime \right)$. With $f = e^{- \alpha r}$: $\nabla^{2}f = \left( \alpha^{2} - 2\alpha/r \right)f$. Then

$$E_{L} = \frac{- \frac{1}{2}\nabla^{2}\psi - \psi/r}{\psi} = - \frac{\alpha^{2}}{2} + \frac{\alpha}{r} - \frac{1}{r} = - \frac{\alpha^{2}}{2} + \frac{\alpha - 1}{r}.$$

Under $|\psi|^{2} \propto e^{- 2\alpha r}$: $\langle 1/r\rangle = \frac{\int_{0}^{\infty}re^{- 2\alpha r}dr}{\int_{0}^{\infty}r^{2}e^{- 2\alpha r}dr} = \frac{1/(2\alpha)^{2}}{2/(2\alpha)^{3}} = \alpha$. Hence $E(\alpha) = - \frac{\alpha^{2}}{2} + (\alpha - 1)\alpha = \frac{\alpha^{2}}{2} - \alpha$, minimum $- \frac{1}{2}$ at $\alpha = 1$. At $\alpha = 1$, $E_{L} = - \frac{1}{2}$ for every $r$: zero variance, because $\psi$ is then the exact eigenfunction. (b) For $\psi = e^{- \beta r^{2}}$: $\langle T\rangle = \frac{3\beta}{2}$, $\langle 1/r\rangle = 2\sqrt{2\beta/\pi}$, so $E(\beta) = \frac{3\beta}{2} - 2\sqrt{\frac{2\beta}{\pi}}$. Setting $dE/d\beta = \frac{3}{2} - \sqrt{\frac{2}{\pi\beta}} = 0$ gives $\beta = \frac{8}{9\pi} = 0.2829$ and $E = - \frac{4}{3\pi} = - 0.4244$ hartree, 15% above $- 0.5$. A Gaussian has the wrong cusp at $r = 0$ and the wrong tail.

**S1.5 — Dominance ratio.** $\Sigma_{t} = 0.3264$, $\Sigma_{a} = 0.1012$ cm⁻¹; $D = 1/3\Sigma_{t} = 1.021$ cm; $L^{2} = D/\Sigma_{a} = 10.09$ cm². With extrapolated half-width $\widetilde{a} = a + 2D = 62.04$ cm: $B_{0} = \pi/2\widetilde{a} = 0.0253$ cm⁻¹, $L^{2}B_{0}^{2} = 0.00647$. The next symmetric mode has $B_{1} = 3B_{0}$, so

$$DR = \frac{k_{1}}{k_{0}} = \frac{1 + L^{2}B_{0}^{2}}{1 + 9L^{2}B_{0}^{2}} = \frac{1.00647}{1.05823} = 0.951.$$

Generations: $g = \ln 10^{- 3}/\ln 0.951 \approx 138$. **Verified correction:** this is the dominance ratio among the modes *symmetric* about the mid-plane, the only ones a symmetric starting source excites. The antisymmetric mode $\sin(2B_0x)$ has $DR = (1+L^2B_0^2)/(1+4L^2B_0^2) = 0.981$; it is fed by the statistical noise and governs the generation-to-generation correlation. The Shannon-entropy figure (Section 1.7) flattens after about 100 generations, consistent with this estimate.

**S1.6 — Skip-ahead cost.** $g^{k}$ is built from the squares $g,g^{2},g^{4},\ldots$, one squaring per binary digit of $k$ ($\lceil\log_{2}k\rceil = 40$ for $k = 10^{12}$), and one multiplication for each 1-bit: $10^{12}$ has 13 of them. With the final multiplication by $x_{n}$: $40 + 13 + 1 =$ **54** modular multiplications, instead of $10^{12}$ steps.

**S1.7 — Autocorrelation time.** Stationarity gives $\operatorname{Var}X = \lambda^{2}\operatorname{Var}X + \sigma_{\epsilon}^{2}$ and $\operatorname{Cov}\left( X_{n},X_{n + t} \right) = \lambda^{t}\operatorname{Var}X$, so $\rho(t) = \lambda^{t}$. Then

$$\tau_{int} = \frac{1}{2} + \sum_{t \geq 1}^{}\lambda^{t} = \frac{1}{2} + \frac{\lambda}{1 - \lambda} = \frac{1}{2}\,\frac{1 + \lambda}{1 - \lambda}.$$

The true variance of the mean is $2\tau_{int}\operatorname{Var}X/N$, so the blocking plateau is $\sqrt{2\tau_{int}}$ times the naive error. Example: $\lambda = 0.9$ gives $\tau_{int} = 9.5$, so the naive error is $\sqrt{19} = 4.4$ times too small.

**S1.8 — Multiplicity generating function.** $G(z) = \sum_{\nu}^{}p_{\nu}z^{\nu}$, so $G(1) = 1$, $G\prime(1) = \sum\nu p_{\nu} = \bar{\nu}$ and $G''(1) = \sum\nu(\nu - 1)p_{\nu} = \overline{\nu(\nu - 1)}$. Hence $\operatorname{Var}(\nu) = G''(1) + G\prime(1) - G\prime(1)^{2}$ and the Diven factor is $D = G''(1)/G\prime(1)^{2}$.

**S1.9 — Scaling of the error.** If generations are independent, $\sigma_{k} \propto 1/\sqrt{N\, n_{act}}$:

$$\sigma = 3.6 \times 10^{- 4}\sqrt{\frac{20\, 000 \times 500}{5000 \times 200}} = 3.6 \times 10^{- 4} \times \sqrt{10} = 1.1 \times 10^{- 3}.$$

The assumption is that generations are uncorrelated. That is nearly true for the global $k$, but false for local tallies in a high-DR system (Chapter 5).
