# 1.6 (f) Normalisation, eigen-structure, generating functions, error and convergence

**Normalisation.** Monte Carlo tallies are normalised *per source particle*. In a fixed-source problem the physical rate follows by multiplying with the source strength (for Cf-252 the neutron emission rate per microgram \[VERIFY: ≈ 2.3×10⁶ n s⁻¹ µg⁻¹\]). In a $k$-calculation tallies are per fission-source neutron; the absolute level is fixed only by the reactor power. Because the Metropolis algorithm samples $|\psi|^{2}$ up to a constant, VMC never needs $\int|\psi|^{2}$ — the normalisation cancels in (1.7).

**Eigenvalues and eigenfunctions.** The Monte Carlo $k$-calculation is a stochastic power iteration (1.4); its output is the largest eigenvalue $k_{0}$ and the fundamental eigenfunction (the converged fission source). Higher modes are not computed, but they set the convergence rate through the dominance ratio, Eq. (1.5). For the one-group diffusion model of a slab of half-width $a$ the modes are $\cos B_{n}x$ with $B_{n} = (2n + 1)\pi/\left( 2\widetilde{a} \right)$ and

$$k_{n} = \frac{\nu\Sigma_{f}}{\Sigma_{a} + DB_{n}^{2}},\quad\quad DR = \frac{k_{1}}{k_{0}} = \frac{1 + L^{2}B_{0}^{2}}{1 + 9L^{2}B_{0}^{2}},\quad L^{2} = \frac{D}{\Sigma_{a}}, \tag{1.10}$$

*Note.* Eq. (1.10) is the dominance ratio among the modes that are **symmetric** about the mid-plane, the ones excited by a symmetric starting source. The antisymmetric mode $\sin(2B_0x)$ has $k_1/k_0 = (1+L^2B_0^2)/(1+4L^2B_0^2)$; it is absent at the start but is fed by the statistical noise, so it governs the generation-to-generation correlation of a long Monte Carlo run.

which approaches 1 for large, loosely coupled systems: the 60 cm PUb slab used below has $DR \approx 0.95$, the small benchmark slabs about 0.4 (Chapter 2).

**Generating functions.** Two generating functions are central to Monte Carlo.

1.  *The characteristic function* $\varphi_{g}(t) = E\left\lbrack e^{itg} \right\rbrack$. The characteristic function of $\sqrt{N}\left( {\bar{G}}_{N} - G \right)$ is $\left\lbrack \varphi_{g - G}\left( t/\sqrt{N} \right) \right\rbrack^{N} = \left\lbrack 1 - \sigma^{2}t^{2}/2N + o(1/N) \right\rbrack^{N} \rightarrow e^{- \sigma^{2}t^{2}/2}$, which is the proof of the CLT (1.2) \[2, Secs. 2.7–2.8\]. The cumulant generating function $\ln\varphi$ also shows that the next correction is proportional to the skewness$/\sqrt{N}$ — the reason MC confidence intervals are unreliable for heavy-tailed scores (Section 1.7).
2.  *The probability generating function of the fission multiplicity,* $G(z) = \sum_{\nu}^{}p_{\nu}z^{\nu}$. Its derivatives give the factorial moments, $\bar{\nu} = G\prime(1)$ and $\overline{\nu(\nu - 1)} = G''(1)$. The second factorial moment controls the correlated “bursts” of neutrons from one fission, which neutron-multiplicity counters (He-3 detectors around a Cf-252 source, as in Chapter 7) exploit; for Cf-252 spontaneous fission $\bar{\nu} \approx 3.76$ \[VERIFY against an evaluated data file\]. Our one-group codes use the simplest unbiased multiplicity sampling, $\lfloor\nu/k + \xi\rfloor$, which preserves $\bar{\nu}$ but not $G''(1)$ — harmless for $k$, wrong for multiplicity-counting tallies.

**Convergence theory and observed order.** For an unbiased estimator the root-mean-square error is $\sigma/\sqrt{N}$, so the theoretical order is $- 1/2$ in $N$. The figure below shows the RMS error over 20 independent seeds for the pure-absorber transmission ($T = 2$); the fitted slope is **−0.493**, against the theoretical −0.5, and the code’s own error estimate (mean of the 20 $s/\sqrt{N}$ values) lies on the measured RMS error — the variance estimator is itself unbiased here because histories are independent.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId59.png
:alt: Observed versus theoretical order of convergence for Monte Carlo.
:width: 80%
:align: center

Observed versus theoretical order of convergence for Monte Carlo.
```

**Efficiency (FOM).** Table 1.3 shows the effect of survival biasing with Russian roulette ($w_{low} = 0.1$, $w_{s} = 0.5$; $10^{6}$ histories, Fortran).

| $T$ **(mfp)** | $c$ | **Tr (analog)** | **FOM analog** | **Tr (implicit)** | **FOM implicit** | **gain** |
|-----------|-----------|-----------|-----------|-----------|-----------|-----------|
| 2             | 0.9 | 0.35641(48)     | 4.4×10⁶        | 0.35697(41)       | 6.7×10⁶          | 1.5      |
| 5             | 0.9 | 0.07665(27)     | 4.7×10⁵        | 0.07682(19)       | 7.5×10⁵          | 1.6      |
| 10            | 0.9 | 0.005543(74)    | 2.3×10⁴        | 0.005624(42)      | 6.4×10⁴          | 2.8      |
| 10            | 0.5 | 0.000125(11)    | 2.0×10³        | 0.000153(9)       | 3.1×10³          | 1.5      |

*Table 1.3 — Figure of merit for analog and survival-biased Monte Carlo. The FOM drops by more than three orders of magnitude between 2 and 10 mean free paths: the deep-penetration problem.*

Survival biasing helps, most in the thick, highly scattering case, but cannot cure deep penetration: what is needed is importance sampling that pushes particles *towards* the detector — weight windows generated from an adjoint (deterministic) calculation, i.e. CADIS (Chapter 8) \[13\].
