# 1.5 (e) Verification

**Exact critical systems.** Table 1.1 compares $k$ with the exact value 1 for the four benchmarks ($N = 20\, 000$, 100 inactive, 500 active generations; Fortran timings on one core).

| **Problem \[7\]** | $k$ **(MC)** | $\sigma$ | $(k - 1)/\sigma$ | **time (s)** |
|-------------------|--------------|----------|------------------|--------------|
| PUb-1-0-SL        | 0.999188     | 0.000321 | −2.53            | 1.1          |
| PUb-1-0-SP        | 1.000422     | 0.000371 | +1.14            | 1.8          |
| Ua-1-0-SL         | 0.999760     | 0.000346 | −0.69            | 1.3          |
| Ua-1-0-SP         | 1.000010     | 0.000360 | +0.03            | 2.1          |

*Table 1.1 — Analog Monte Carlo* $k$ *against exact transport solutions.*

Three of four results lie within $1.2\sigma$. The $- 2.5\sigma$ slab result is **not** a bug: rerunning with five times as many histories per generation gives $0.999840 \pm 0.000150$ ($- 1.1\sigma$), and a different seed gives $1.000108 \pm 0.000349$ ($+ 0.3\sigma$). With four independent tests, one $2.5\sigma$ excursion has a probability of a few per cent — the student should learn to treat such a result by *repeating with independent seeds*, not by “fixing” the code.

**Fixed source with an exact answer.** For a pure absorber ($c = 0$) the transmission is $e^{- T}$; the convergence study of Section 1.6 uses $T = 2$ ($e^{- 2} = 0.135335$). With scattering ($T = 2$, $c = 0.9$, $10^{6}$ histories) the analog and implicit estimates, $0.35641 \pm 0.00048$ and $0.35697 \pm 0.00041$, agree with the independent deterministic $S_{16}$ first-collision result $0.35648$ of Chapter 2.

**Spatial shape.** The Ua-1-0-SP fundamental mode tallied per unit volume is compared with diffusion theory in the figure below; Sood et al. give transport flux ratios only for the slabs, which are checked with $S_{N}$ in Chapter 2.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId52.png
:alt: Fundamental-mode flux in the one-group Godiva sphere, Monte Carlo against diffusion theory. Diffusion predicts k=0.952 for this exactly critical sphere.
:width: 80%
:align: center

Fundamental-mode flux in the one-group Godiva sphere, Monte Carlo against diffusion theory. Diffusion predicts k=0.952 for this exactly critical sphere.
```

**Hydrogen.** VMC gives $E(1.0) = - 0.500000$ with zero variance, and every other $\alpha$ lies above $- 1/2$ and on the exact curve $\alpha^{2}/2 - \alpha$ within error bars (Table 1.2).

| $\alpha$                      | **0.6**     | **0.8**     | **0.9**     | **1.0**   | **1.1**     | **1.2**     | **1.4**     |
|---------|---------|---------|---------|---------|---------|---------|---------|
| VMC $E(\alpha)$               | −0.4236(52) | −0.4831(27) | −0.4965(14) | −0.500000 | −0.4948(13) | −0.4792(31) | −0.4203(65) |
| exact $\alpha^{2}/2 - \alpha$ | −0.4200     | −0.4800     | −0.4950     | −0.5000   | −0.4950     | −0.4800     | −0.4200     |
| Var$\left( E_{L} \right)$     | 0.0523      | 0.0268      | 0.0082      | 0         | 0.0110      | 0.0490      | 0.2914      |

*Table 1.2 — VMC for hydrogen,* $10^{5}$ *steps per* $\alpha$*,* $\delta = 1$*, blocking errors in parentheses.*

```{figure} /monte-carlo-deterministic-methods/_img/media-rId55.png
:alt: Left: VMC energy versus the variational parameter, with the exact curve; right: variance of the local energy, which vanishes at the exact eigenfunction.
:width: 80%
:align: center

Left: VMC energy versus the variational parameter, with the exact curve; right: variance of the local energy, which vanishes at the exact eigenfunction.
```
