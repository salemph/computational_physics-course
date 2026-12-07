# 1.1 (a) Theory and illustration

## 1.1.1 Monte Carlo as statistical estimation

A Monte Carlo calculation estimates an expectation. If $x$ is distributed with density $f(x)$ and $g$ is a score function, then

$$G = E\lbrack g\rbrack = \int g(x)f(x)\, dx \approx {\bar{G}}_{N} = \frac{1}{N}\sum_{i = 1}^{N}g\left( x_{i} \right),\quad\quad x_{i} \sim f. \tag{1.1}$$

${\bar{G}}_{N}$ is unbiased; by the law of large numbers it converges to $G$, and by the **central limit theorem** (CLT) \[2, Secs. 2.6–2.8\]

$$\sqrt{N}\,\left( {\bar{G}}_{N} - G \right)\ \overset{d}{\rightarrow}\ \mathcal{N}\left( 0,\sigma^{2} \right),\quad\quad\sigma^{2} = \operatorname{Var}\lbrack g\rbrack,\quad\quad s_{\bar{G}} = \frac{s}{\sqrt{N}}. \tag{1.2}$$

The error therefore falls as $N^{- 1/2}$ **in any dimension** — the reason Monte Carlo wins for the six-dimensional transport problem. The quality of a scheme is summarised by the **figure of merit** $FOM = 1/\left( R^{2}T \right)$, with $R = s_{\bar{G}}/\bar{G}$ the relative error and $T$ the computing time; since $R^{2} \propto 1/N \propto 1/T$, the FOM is constant for a given algorithm, and variance reduction aims to increase it \[1, Sec. 7-4\], \[4\].

## 1.1.2 Sampling

-   **Inversion.** If $F$ is the cumulative distribution, $x = F^{- 1}(\xi)$ \[2, Sec. 3.1\]. The free-flight distance has $f(s) = \Sigma_{t}e^{- \Sigma_{t}s}$, so

$$s = - \frac{\ln\xi}{\Sigma_{t}}. \tag{1.3}$$

-   **Isotropic direction:** $\mu = 2\xi_{1} - 1$, $\varphi = 2\pi\xi_{2}$, $\Omega = \left( \sqrt{1 - \mu^{2}}\cos\varphi,\sqrt{1 - \mu^{2}}\sin\varphi,\mu \right)$.
-   **Uniform point in a sphere:** $r = R\,\xi^{1/3}$ (inversion of $F(r) = r^{3}/R^{3}$).
-   **Discrete events:** choose scatter, fission or capture with probabilities $\Sigma_{s}/\Sigma_{t}$, $\Sigma_{f}/\Sigma_{t}$, $\Sigma_{c}/\Sigma_{t}$ using one $\xi$ \[2, Sec. 3.3\].
-   **Rejection** for distributions without an invertible CDF, such as the Watt fission spectrum $f(E) \propto e^{- E/a}\sinh\sqrt{bE}$ \[2, Sec. 3.5\]; the algorithm we use in the Geant4 application (Chapter 7) was checked by sampling $4 \times 10^{5}$ energies: the sample means 2.307 MeV (Cf-252, $a = 1.025$ MeV, $b = 2.926$ MeV$^{- 1}$) and 2.028 MeV (U-235) agree with the exact Watt mean $3a/2 + a^{2}b/4$ = 2.306 and 2.031 MeV.
-   **Markov-chain sampling** (Metropolis, M(RT)$^{2}$) when only ratios $f(x\prime)/f(x)$ are available \[6\], \[2, Sec. 3.7\]: the walker proposes $x\prime$ and accepts with probability $\min\left\lbrack 1,f(x\prime)/f(x) \right\rbrack$. Detailed balance makes $f$ the stationary distribution; the price is that successive samples are *correlated*.

## 1.1.3 Neutron transport as a random walk

The integral form (0.3) of the transport equation is a Neumann series: the collision density is the sum of contributions of neutrons that have made $0,1,2,\ldots$ collisions. Simulating flights and collisions with the physical probabilities (“analog” Monte Carlo) samples exactly this series \[1, Sec. 7-3\], \[2, Secs. 6.1–6.4\], \[4\]. Scores (“tallies”) convert the random walks into estimates:

-   **collision estimator** of the scalar flux in a volume $V$: $\widehat{\phi} = \frac{1}{NV}\sum_{\text{collisions in }V}^{}\frac{1}{\Sigma_{t}}$;
-   **track-length estimator:** $\widehat{\phi} = \frac{1}{NV}\sum_{\text{tracks in }V}^{}\ell$ (better in thin or void regions; used in our Geant4 detectors);
-   **next-event (point-detector) estimator:** $\widehat{\phi}\left( \mathbf{r}_{d} \right) = \sum\frac{p\left( \Omega \rightarrow \Omega_{d} \right)\, e^{- \tau}}{\left| \mathbf{r}_{d} - \mathbf{r} \right|^{2}}$ (MCNP F5, SCALE pointDetector) — unbiased but with infinite variance if collisions can occur arbitrarily close to $\mathbf{r}_{d}$ \[1, Sec. 7-7\], \[4\].

```{figure} /monte-carlo-deterministic-methods/_img/media-rId34.png
:alt: Analog Monte Carlo in a slab: each history is a random sequence of free flights (straight lines) and collisions (dots) that ends in transmission, reflection or absorption.
:width: 80%
:align: center

Analog Monte Carlo in a slab: each history is a random sequence of free flights (straight lines) and collisions (dots) that ends in transmission, reflection or absorption.
```

## 1.1.4 The $k$-eigenvalue and power iteration

Writing (0.1) as $L\psi = \frac{1}{k}F\psi$, with $L$ the transport-loss-minus-scattering operator and $F$ the fission operator, the source iteration

$$S^{(g + 1)} = \frac{1}{k^{(g)}}FL^{- 1}S^{(g)},\quad\quad k^{(g + 1)} = \frac{\langle FL^{- 1}S^{(g)}\rangle}{\langle S^{(g)}\rangle} = k^{(g)}\frac{\langle S^{(g + 1)}\rangle}{\langle S^{(g)}\rangle} \tag{1.4}$$

converges to the fundamental mode. Monte Carlo performs exactly this power iteration, with $L^{- 1}$ evaluated by random walks of one *generation* (cycle) of $N$ neutrons \[1, Sec. 7-8\], \[11\]. If the source is expanded in the eigenfunctions $S_{n}$ of $FL^{- 1}$, with eigenvalues $k_{0} > \left| k_{1} \right| \geq \ldots$,

$$S^{(g)} \propto S_{0} + \sum_{n \geq 1}^{}a_{n}(\frac{k_{n}}{k_{0}})^{g}S_{n}, \tag{1.5}$$

so the error in the *source* decays like $\left( k_{1}/k_{0} \right)^{g}$. The **dominance ratio** $DR = k_{1}/k_{0}$ controls (i) how many inactive generations are needed and (ii) how strongly successive generations are correlated (Section 1.7). The eigenvalue $k$ converges faster than the source shape, because it is a ratio of integrals \[11\].

```{figure} /monte-carlo-deterministic-methods/_img/media-rId38.png
:alt: Power iteration: an arbitrary starting source loses its higher harmonics generation by generation and settles into the fundamental mode (schematic, dominance ratio 0.6).
:width: 80%
:align: center

Power iteration: an arbitrary starting source loses its higher harmonics generation by generation and settles into the fundamental mode (schematic, dominance ratio 0.6).
```

```{figure} /monte-carlo-deterministic-methods/_img/media-rId41.png
:alt: Analog Monte Carlo k-eigenvalue algorithm as implemented in mckeff.py / mckeff.f90.
:width: 80%
:align: center

Analog Monte Carlo k-eigenvalue algorithm as implemented in mc_keff.py / mc_keff.f90.
```
