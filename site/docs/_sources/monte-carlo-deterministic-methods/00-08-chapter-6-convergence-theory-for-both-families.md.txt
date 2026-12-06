# Chapter 6 — Convergence Theory for Both Families

> **In simple words.** “Converged” means three different things. A *discretised* answer converges when making the mesh finer stops changing it — but only if the scheme is **stable**. An *iteration* converges when the remaining error is small — not merely the last step. A *Monte Carlo* answer converges when the error bar is honest — which we can test by repeating the calculation many times and checking that the true value falls inside the bar about 68% of the time.

Chapters 1–5 measured convergence orders case by case. This chapter states the theory behind them in one place — what “converges” means for a discretisation, an iteration and a statistical estimate — and tests the two assumptions that are most often violated in practice: *stability* of a discretisation and *validity of the error bar* of a Monte Carlo tally.

## 6.1 (a) Theory and illustration

**Three kinds of convergence.**

| **Kind** | **Quantity** | **Converges if** | **Rate** | **Test** |
|----|----|----|----|----|
| Discretisation | $`u_{h} \rightarrow u`$ as $`h \rightarrow 0`$ | consistent **and** stable (Lax) \[23\] | 
$$
O\left( h^{p} \right)
$$ | observed order, Richardson, GCI \[22\] |
| Iteration | 
$$
x^{(n)} \rightarrow x_{h}
$$ | 
$$
\rho(M) < 1
$$ | 
$$
\rho^{n}
$$ | spectral radius, residual (Ch. 5) |
| Statistical | 
$$
{\bar{G}}_{N} \rightarrow G
$$ | finite variance (CLT) | 
$$
N^{- 1/2}
$$ | coverage, VOV, FOM stability |

A complete calculation has all three: a Monte Carlo $`k`$-eigenvalue run has statistical error, an iteration (source convergence) and — with multigroup data — a discretisation in energy; an $`S_{N}`$ result has discretisation and iteration error. Each must be shown to be small.

**Lax equivalence theorem** \[23\]. For a well-posed linear problem and a consistent discretisation, stability is necessary and sufficient for convergence. *Consistency* (the scheme reproduces the equation as $`h \rightarrow 0`$) is easy to check by Taylor expansion; *stability* (errors are not amplified without bound) is the condition that fails in practice.

**Central limit theorem and its fine print.** $`{\bar{G}}_{N}`$ is asymptotically normal with $`\sigma/\sqrt{N}`$ *if* the score has a finite variance and *if* $`N`$ is large enough that the sample has explored the tail of the score distribution. The Berry–Esseen bound makes “large enough” quantitative: the error of the normal approximation is at most $`C\, E|g - G|^{3}/\left( \sigma^{3}\sqrt{N} \right)`$ — large for skewed, rare-event scores. Two diagnostics follow (both used by MCNP):

$$
R = \frac{s_{\bar{G}}}{\bar{G}},\quad\quad VOV = \frac{\sum\left( g_{i} - \bar{g} \right)^{4}}{\lbrack\sum\left( g_{i} - \bar{g} \right)^{2}\rbrack^{2}} - \frac{1}{N},\quad\quad(6.1)
$$python

the relative error and the relative variance of the variance; an error bar is trustworthy only if $`R \lesssim 0.05`$–$`0.1`$, $`VOV < 0.1`$, and both fall as $`1/N`$.

## 6.2 (b) Analytical schemes

**Consistency and stability of three streaming schemes.** For $`\mu\psi' + \psi = 0`$ on cells of optical width $`\tau`$, writing $`r = \tau/\mu`$,

$$
\text{explicit Euler: }\psi_{i + 1} = (1 - r)\psi_{i},\quad\quad\text{implicit (step): }\psi_{i + 1} = \frac{\psi_{i}}{1 + r},\quad\quad\text{diamond: }\psi_{i + 1} = \frac{1 - r/2}{1 + r/2}\psi_{i}.\quad\quad(6.2)
$$python

All three are consistent with $`e^{- r}`$ (truncation errors $`O\left( r^{2} \right)`$, $`O\left( r^{2} \right)`$, $`O\left( r^{3} \right)`$ per cell, i.e. orders 1, 1, 2). Stability requires the amplification factor to have modulus $`\leq 1`$: implicit and diamond satisfy this for every $`r`$ (A-stable); explicit Euler only for $`r \leq 2`$. By Lax, explicit Euler converges only once the mesh is fine enough — and gives nonsense before that.

**Richardson extrapolation and the grid convergence index.** With results $`u_{1},u_{2},u_{3}`$ on meshes refined by a factor 2, the observed order is $`p = \log_{2}\frac{u_{3} - u_{2}}{u_{2} - u_{1}}`$, the extrapolated value $`u_{\infty} \approx u_{1} + \frac{u_{1} - u_{2}}{2^{p} - 1}`$, and Roache’s grid convergence index \[22\]

$$
GCI = F_{s}\frac{\left| \left( u_{1} - u_{2} \right)/u_{1} \right|}{2^{p} - 1},\quad\quad F_{s} = 1.25\ \text{(three meshes)},\quad\quad(6.3)
$$python

is a conservative relative error band for $`u_{1}`$.

**Coverage.** If the CLT holds, the interval $`\bar{G} \pm \sigma`$ contains $`G`$ with probability 0.683 and $`\bar{G} \pm 2\sigma`$ with 0.954. Measuring these frequencies over many independent replicas is the most direct test of a Monte Carlo error bar.

## 6.3 (c) Numerical schemes

- **Stability study:** exit flux of a pure absorber, $`T = 4`$, $`\mu = 0.5`$ (exact $`e^{- 8} = 3.354626 \times 10^{- 4}`$), 1 to 256 cells, three schemes (6.2).
- **Coverage study:** $`R`$ replicas of the beam-transmission problem, each with its own random-number stream obtained by skip-ahead ($`10^{9}`$ numbers per replica, Chapter 3); reference values exact ($`e^{- T}`$) or from $`S_{256}`$ with 4000–8000 cells (0.356501 for $`T = 2`$, $`c = 0.9`$; 0.076650 for $`T = 5`$, $`c = 0.9`$).
- **GCI:** the three finest $`S_{16}`$ meshes of Chapter 2.

Codes: `conv_demo.py` / `conv_demo.f90` (Appendix C), modes `coverage` and `stability`; identical output in both languages.

## 6.4 (d)–(e) Results and verification

**Lax equivalence demonstrated** (exit flux, exact $`3.3546 \times 10^{- 4}`$):

| **cells** | 
$$
\tau
$$ | **explicit Euler** | **implicit (step)** | **diamond difference** |
|----|----|----|----|----|
| 1 | 4.0 | −7.0 | 0.111 | −0.600 |
| 2 | 2.0 | +9.0 | 0.0400 | 0.111 |
| 4 | 1.0 | 1.0 | 0.0123 | 0.0 |
| 8 | 0.5 | 0.0 | 
$$
3.91 \times 10^{- 3}
$$ | 
$$
1.52 \times 10^{- 4}
$$ |
| 32 | 0.125 | 
$$
1.00 \times 10^{- 4}
$$ | 
$$
7.92 \times 10^{- 4}
$$ | 
$$
3.22 \times 10^{- 4}
$$ |
| 256 | 0.0156 | 
$$
2.95 \times 10^{- 4}
$$ | 
$$
3.79 \times 10^{- 4}
$$ | 
$$
3.352 \times 10^{- 4}
$$ |

*Table 6.1 — Consistent schemes, different stability.* Explicit Euler gives −7, +9 and 1 for coarse cells ($`r > 2`$, unstable) and converges only once $`r < 2`$; the implicit scheme is stable but first order (still 13% high at 256 cells); diamond difference is stable and second order but *oscillates* (negative at one cell, zero at four) — the negative-flux pitfall of Chapter 2.

<figure>
<img src="docs/monte-carlo-deterministic-methods/media/media/image33.png" style="width:3.73333in;height:2.47131in" alt="Lax equivalence: consistency plus stability gives convergence; the shaded region is where explicit Euler is unstable." />
<figcaption aria-hidden="true"><p>Lax equivalence: consistency plus stability gives convergence; the shaded region is where explicit Euler is unstable.</p></figcaption>
</figure>

**Do Monte Carlo error bars mean what they say?** (1000 replicas each; Fortran and Python identical):

| **problem** | $`N`$ **per replica** | 
$$
P\left( |err| < 1\sigma \right)
$$ | 
$$
P\left( |err| < 2\sigma \right)
$$ | **mean** $`R`$ | **mean VOV** | **zero-score replicas** |
|----|----|----|----|----|----|----|
| $`T = 2`$, $`c = 0`$, analog | 1000 | 0.690 | 0.962 | 0.080 | 0.005 | 0 |
| $`T = 2`$, $`c = 0.9`$, analog | 1000 | 0.680 | 0.943 | 0.043 | 0.0004 | 0 |
| $`T = 5`$, $`c = 0.9`$, analog | 1000 | 0.660 | 0.954 | 0.111 | 0.010 | 0 |
| $`T = 5`$, $`c = 0.9`$, implicit capture | 1000 | 0.682 | 0.950 | 0.077 | 0.010 | 0 |
| $`T = 10`$, $`c = 0`$, analog | 2000 | **0.096** | **0.100** | 0.99 | **0.98** | **0.90** |
| *theory (normal)* |  | *0.683* | *0.954* |  |  |  |

*Table 6.2 — Coverage of Monte Carlo confidence intervals.* For well-sampled tallies the quoted intervals have exactly the advertised coverage. In the deep-penetration case 90% of the replicas score nothing and report $`0 \pm 0`$; the interval covers the truth in only 10% of replicas, and the diagnostics flag it: $`R \approx 1`$ and VOV $`\approx 1`$, far above the 0.1 limits.

**Grid convergence index of the** $`S_{N}`$ **eigenvalue.** From the three finest meshes of Chapter 2 (Ua-1-0-SL, $`S_{16}`$-DG): $`p = 1.97`$, $`GCI = 1.8 \times 10^{- 7}`$ on $`k = 1.00000061`$; the true discretisation error relative to the Richardson value is $`1.4 \times 10^{- 7}`$ — inside the GCI band.

## 6.5 (f) Summary of observed orders in these notes

| **Method** | **Quantity** | **Theory** | **Observed** | **Chapter** |
|----|----|----|----|----|
| Monte Carlo (any estimator) | RMS error vs $`N`$ | −1/2 | −0.493 | 1 |
| Diamond difference ($`S_{N}`$) | $`k`$ vs $`h`$ | 2 | 1.995–2.002 | 2 |
| Gauss–Legendre $`S_{N}`$, vacuum slab | $`k`$ vs $`N`$ | algebraic | −2.10 | 2 |
| Double-Gauss $`S_{N}`$ | $`k`$ vs $`N`$ | spectral-like | $`10^{- 2} \rightarrow 5 \times 10^{- 7}`$ from $`S_{4}`$ to $`S_{8}`$ | 2 |
| Finite-volume diffusion | $`k`$ vs $`h`$ | 2 | 2.000 | 2 |
| Collision probability (flat source) | $`k`$ vs $`h`$ | 2 | ≈ 2 | 2 |
| Finite differences, hydrogen | $`E_{n}`$ vs $`h`$ | 2 | 1.999 | 2 |
| Numerov, hydrogen (series start) | $`E_{1}`$ vs $`h`$ | 4 | 3.997 | App. B |
| Numerov, naive start | $`E_{1}`$ vs $`h`$ | \(4\) | 1.97 | App. B |
| Source iteration | error per sweep | 
$$
\rho = c
$$ | $`\rho = c`$ to 4 digits | 2 |
| DSA | error per sweep | 
$$
\rho \leq 0.2247c
$$ | 0.079–0.197 | 2 |
| Power iteration | error per outer | DR | $`\propto 1/(1 - DR)`$ iterations | 5 |
| Neumann series | 
$$
T_{n + 1}/T_{n}
$$ | 
$$
\rho\left( cP^{T} \right)
$$ | 0.704717 = 0.704717 | 3 |
| Deterministic slowing down | $`p`$ vs $`\Delta u`$ | 2 | converged to $`10^{- 6}`$ | 4 |

*Table 6.3 — Every convergence claim in the notes, theory against measurement.*

## 6.6 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — convergence to the wrong answer.** Finite-volume diffusion converges with perfect order 2 to $`k = 0.9072`$ for a slab whose true $`k`$ is 1 (Chapter 2). Convergence verifies the *solution of the equations*, never the *equations themselves* (validation).

**Pitfall 2 — “converged” because unstable schemes have not yet been refined.** Table 6.1, explicit Euler: two coarse meshes give −7 and +9; a student who compares them concludes nothing converges, but one who compares 4 and 8 cells sees 1.0 and 0.0 and may believe the answer is 0.

**Pitfall 3 — a zero result with zero error.** Table 6.2, last row: most replicas report $`0 \pm 0`$. A tally with no scores is not a measurement of zero; it is the absence of a measurement.

**Pitfall 4 — false iterative convergence.** Chapter 5: a step of $`10^{- 8}`$ hid an error of $`7 \times 10^{- 3}`$.

**Pitfall 5 — correlated samples.** Chapter 1: local tallies in a high-DR system have error bars 7.8 times too small; coverage would be far below 68%.

**Key points to remember.** (1) Lax: consistency + stability = convergence; an unstable scheme can give −7 and +9 for an answer of 0.0003. (2) Measure the observed order and use Richardson/GCI to estimate discretisation error. (3) Monte Carlo error bars are honest for well-sampled tallies (68%/95% coverage) and dishonest for rare events (10% coverage) — check $`R`$, VOV and the number of non-zero scores. (4) Converging is not validating: a converged diffusion answer can be 9% wrong.

## 6.7 (h) Exercises (solutions in Appendix A)

**6.1** Show that the truncation error of diamond difference per cell is $`r^{3}/12`$ and that of the step scheme $`r^{2}/2`$, and hence derive the global orders 2 and 1.

**6.2** For a Bernoulli score with $`p \ll 1`$, show that $`R \approx 1/\sqrt{Np}`$ and $`VOV \approx 1/(Np)`$. For $`p = e^{- 10}`$ and $`N = 2000`$, compute both and compare with Table 6.2.

**6.3** Compute the GCI for the diffusion eigenvalue from the meshes 80, 160, 320 cells of Chapter 2 and check whether the exact diffusion eigenvalue lies inside the band.

**6.4** Explain why coverage of 1σ intervals is 0.66–0.69 rather than exactly 0.683 in Table 6.2 (sampling error of a frequency over 1000 replicas).

## References for Chapter 6

\[2\] Kalos & Whitlock (2008), Secs. 2.6–2.8. \[4\] Lux & Koblinger (1991), Ch. 7. \[22\] Roache (1994). \[23\] Lax & Richtmyer (1956). \[18\] MCNP6.2 manual (tally statistical checks).
