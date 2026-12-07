# 6.4 (d)–(e) Results and verification

**Lax equivalence demonstrated** (exit flux, exact $3.3546 \times 10^{- 4}$):

| **cells** | $\tau$ | **explicit Euler**     | **implicit (step)**    | **diamond difference**  |
|---------------|---------------|---------------|---------------|---------------|
| 1         | 4.0    | −7.0                   | 0.111                  | −0.600                  |
| 2         | 2.0    | +9.0                   | 0.0400                 | 0.111                   |
| 4         | 1.0    | 1.0                    | 0.0123                 | 0.0                     |
| 8         | 0.5    | 0.0                    | $3.91 \times 10^{- 3}$ | $1.52 \times 10^{- 4}$  |
| 32        | 0.125  | $1.00 \times 10^{- 4}$ | $7.92 \times 10^{- 4}$ | $3.22 \times 10^{- 4}$  |
| 256       | 0.0156 | $2.95 \times 10^{- 4}$ | $3.79 \times 10^{- 4}$ | $3.352 \times 10^{- 4}$ |

*Table 6.1 — Consistent schemes, different stability.* Explicit Euler gives −7, +9 and 1 for coarse cells ($r > 2$, unstable) and converges only once $r < 2$; the implicit scheme is stable but first order (still 13% high at 256 cells); diamond difference is stable and second order but *oscillates* (negative at one cell, zero at four) — the negative-flux pitfall of Chapter 2.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId186.png
:alt: Lax equivalence: consistency plus stability gives convergence; the shaded region is where explicit Euler is unstable.
:width: 80%
:align: center

Lax equivalence: consistency plus stability gives convergence; the shaded region is where explicit Euler is unstable.
```

**Do Monte Carlo error bars mean what they say?** (1000 replicas each; Fortran and Python identical):

| **problem**                          | $N$ **per replica** | $P\left( \vert err\vert  < 1\sigma \right)$ | $P\left( \vert err\vert  < 2\sigma \right)$ | **mean** $R$ | **mean VOV** | **zero-score replicas** |
|-----------|-----------|-----------|-----------|-----------|-----------|-----------|
| $T = 2$, $c = 0$, analog             | 1000                | 0.690                             | 0.962                             | 0.080        | 0.005        | 0                       |
| $T = 2$, $c = 0.9$, analog           | 1000                | 0.680                             | 0.943                             | 0.043        | 0.0004       | 0                       |
| $T = 5$, $c = 0.9$, analog           | 1000                | 0.660                             | 0.954                             | 0.111        | 0.010        | 0                       |
| $T = 5$, $c = 0.9$, implicit capture | 1000                | 0.682                             | 0.950                             | 0.077        | 0.010        | 0                       |
| $T = 10$, $c = 0$, analog            | 2000                | **0.096**                         | **0.100**                         | 0.99         | **0.98**     | **0.90**                |
| *theory (normal)*                    |                     | *0.683*                           | *0.954*                           |              |              |                         |

*Table 6.2 — Coverage of Monte Carlo confidence intervals.* For well-sampled tallies the quoted intervals have exactly the advertised coverage. In the deep-penetration case 90% of the replicas score nothing and report $0 \pm 0$; the interval covers the truth in only 10% of replicas, and the diagnostics flag it: $R \approx 1$ and VOV $\approx 1$, far above the 0.1 limits.

**Grid convergence index of the** $S_{N}$ **eigenvalue.** From the three finest meshes of Chapter 2 (Ua-1-0-SL, $S_{16}$-DG): $p = 1.97$, $GCI = 1.8 \times 10^{- 7}$ on $k = 1.00000061$; the true discretisation error relative to the Richardson value is $1.4 \times 10^{- 7}$ — inside the GCI band.

## Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

```{runcode} python
:file: mc/code/conv/conv_demo.py
```

```{runcode} fortran
:file: mc/code/conv/conv_demo.f90
```
