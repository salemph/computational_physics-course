# Chapter 1 — Monte Carlo

**E1.1** Derive the sampling rules $r = R\xi^{1/3}$ (uniform point in a sphere), $s = - \ln\xi/\Sigma_{t}$ (flight distance), and the rule for a direction uniform on the unit sphere.

**E1.2** The analog transmission score of a pure absorber is Bernoulli with $p = e^{- T}$. Find the relative error after $N$ histories, and the number of histories for 1% relative error at $T = 2$, 5 and 10 mean free paths.

**E1.3** Prove that implicit capture with Russian roulette is unbiased. Why does it change nothing for a pure absorber?

**E1.4** (a) For $\psi = e^{- \alpha r}$, derive $E_{L}$ and $E(\alpha)$ and show the variance vanishes at $\alpha = 1$. (b) Repeat the variational calculation with $\psi = e^{- \beta r^{2}}$.

**E1.5** Estimate, with one-group diffusion theory, the dominance ratio of a PUb slab of half-thickness 60 cm, and the generations needed to damp the first harmonic of the source by $10^{- 3}$.

**E1.6** How many modular multiplications does skip-ahead by $k = 10^{12}$ steps need?

**E1.7** For $X_{n + 1} = \lambda X_{n} + \epsilon_{n}$ (independent noise), show $\tau_{int} = \frac{1}{2}\frac{1 + \lambda}{1 - \lambda}$ and relate it to the blocking plateau.

**E1.8** For a multiplicity distribution $p_{\nu}$ with generating function $G(z)$, express $\bar{\nu}$, $\operatorname{Var}(\nu)$ and the Diven factor $\overline{\nu(\nu - 1)}/{\bar{\nu}}^{2}$.

**E1.9** (course code) With `mc_keff`, the error of $k$ for $N = 20\, 000$ per generation and 500 active generations is $3.6 \times 10^{- 4}$. Predict the error for $N = 5000$ and 200 active generations, and state the assumption.
