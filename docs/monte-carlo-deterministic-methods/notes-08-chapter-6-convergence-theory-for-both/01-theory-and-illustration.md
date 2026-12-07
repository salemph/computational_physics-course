# 6.1 (a) Theory and illustration

**Three kinds of convergence.**

| **Kind**       | **Quantity**                               | **Converges if**                       | **Rate**                | **Test**                               |
|---------------|---------------|---------------|---------------|---------------|
| Discretisation | $u_{h} \rightarrow u$ as $h \rightarrow 0$ | consistent **and** stable (Lax) \[23\] | $O\left( h^{p} \right)$ | observed order, Richardson, GCI \[22\] |
| Iteration      | $x^{(n)} \rightarrow x_{h}$                | $\rho(M) < 1$                          | $\rho^{n}$              | spectral radius, residual (Ch. 5)      |
| Statistical    | ${\bar{G}}_{N} \rightarrow G$              | finite variance (CLT)                  | $N^{- 1/2}$             | coverage, VOV, FOM stability           |

A complete calculation has all three: a Monte Carlo $k$-eigenvalue run has statistical error, an iteration (source convergence) and — with multigroup data — a discretisation in energy; an $S_{N}$ result has discretisation and iteration error. Each must be shown to be small.

**Lax equivalence theorem** \[23\]. For a well-posed linear problem and a consistent discretisation, stability is necessary and sufficient for convergence. *Consistency* (the scheme reproduces the equation as $h \rightarrow 0$) is easy to check by Taylor expansion; *stability* (errors are not amplified without bound) is the condition that fails in practice.

**Central limit theorem and its fine print.** ${\bar{G}}_{N}$ is asymptotically normal with $\sigma/\sqrt{N}$ *if* the score has a finite variance and *if* $N$ is large enough that the sample has explored the tail of the score distribution. The Berry–Esseen bound makes “large enough” quantitative: the error of the normal approximation is at most $C\, E|g - G|^{3}/\left( \sigma^{3}\sqrt{N} \right)$ — large for skewed, rare-event scores. Two diagnostics follow (both used by MCNP):

$$R = \frac{s_{\bar{G}}}{\bar{G}},\quad\quad VOV = \frac{\sum\left( g_{i} - \bar{g} \right)^{4}}{\lbrack\sum\left( g_{i} - \bar{g} \right)^{2}\rbrack^{2}} - \frac{1}{N}, \tag{6.1}$$

the relative error and the relative variance of the variance; an error bar is trustworthy only if $R \lesssim 0.05$–$0.1$, $VOV < 0.1$, and both fall as $1/N$.
