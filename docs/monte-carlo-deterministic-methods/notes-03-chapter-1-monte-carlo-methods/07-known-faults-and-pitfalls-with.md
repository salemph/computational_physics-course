# 1.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — unconverged fission source.** In a large system the source shape converges as ${DR}^{g}$. In a PUb slab of half-thickness 60 cm (DR ≈ 0.95) we started all neutrons at $x = 0.98a$. Within ten generations $k_{g}$ looked “reasonable” (mean 1.92, against 2.28 at convergence), but the Shannon entropy took **≈ 100 generations** to reach its plateau. Any tally accumulated before that is biased. The cure is to monitor $H_{g}$, not just $k_{g}$, and to start from a source spread over all fissile material \[11\].

```{figure} /monte-carlo-deterministic-methods/_img/media-rId63.png
:alt: Pitfall: kg converges long before the source distribution; the Shannon entropy reveals it.
:width: 80%
:align: center

Pitfall: k_g converges long before the source distribution; the Shannon entropy reveals it.
```

**Pitfall 2 — correlated generations make error bars too small.** The textbook error $s/\sqrt{n_{active}}$ assumes independent generations; power iteration correlates them. We ran 30 independent replicas of the 60 cm slab ($N = 500$, 60 inactive, 200 active) and compared the *true* scatter of the replica means with the *quoted* $\sigma$:

| **Tally**                   | **quoted** $\sigma$ **(mean of 30)** | **true** $\sigma$ **(spread of 30 replicas)** | **ratio** |
|------------------|------------------|------------------|------------------|
| $k_{eff}$ (global)          | 0.00598                              | 0.00618                                       | **1.03**  |
| flux in bin 2 of 20 (local) | 0.00911                              | 0.0711                                        | **7.8**   |

The global $k$ is almost insensitive, but the local flux has a lag-1 autocorrelation of 0.74 between generations and its error bar is too small by a factor of eight. This is the classic real-world failure of Monte Carlo criticality calculations \[11\].

**Pitfall 3 — correlated Markov-chain samples (VMC).** With a small Metropolis step ($\delta = 0.2$, acceptance 0.96) the naive error of $E$ is $2.0 \times 10^{- 4}$, but the blocking analysis plateaus at $2.8 \times 10^{- 3}$ — **14 times larger**. Always analyse the error as a function of block size and quote the plateau.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId66.png
:alt: Pitfall: naive error versus blocked error for correlated Metropolis samples.
:width: 80%
:align: center

Pitfall: naive error versus blocked error for correlated Metropolis samples.
```

**Pitfall 4 — a bad random-number generator.** Kalos and Whitlock’s example generator $x_{n + 1} = \left( 2^{18} + 1 \right)x_{n} + 1 \bmod 2^{35}$ \[2, Eq. 9.22, Sec. 9.3.2\] puts all consecutive pairs on two lines (figure below). Remarkably, it still estimates $\pi$ from $P\left( \xi_{1}^{2} + \xi_{2}^{2} < 1 \right)$ acceptably (3.1445 against 3.1426 for the good generator, $2 \times 10^{5}$ pairs) — the lesson is that *passing one test proves nothing*; a transport calculation that uses consecutive pairs (direction cosines!) would be badly wrong.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId69.png
:alt: Pitfall: consecutive pairs from a good and a bad linear congruential generator.
:width: 80%
:align: center

Pitfall: consecutive pairs from a good and a bad linear congruential generator.
```

**Further pitfalls (discussed in the exercises).** (i) Point detectors inside or next to scattering media have infinite variance unless an exclusion sphere is used; (ii) a tally with a few huge scores (heavy tail) can look converged while being biased — check the variance of the variance and the FOM history \[4\]; (iii) the population-control step introduces an $O(1/N)$ bias in $k$; (iv) Monte Carlo cannot detect errors in the *nuclear data* — the one-group “Godiva” sphere is exactly critical by construction, the real Godiva only within the data uncertainty.

**Key points to remember.** (1) Sample distances with $s = - \ln\xi/\Sigma_{t}$, directions isotropically, events by their probabilities. (2) The error falls as $1/\sqrt{N}$ in any dimension; the figure of merit $1/\left( R^{2}T \right)$ measures efficiency. (3) A $k$-calculation is a power iteration over generations: discard inactive generations until the Shannon entropy is flat. (4) Error bars assume independent samples — correlated generations or Metropolis steps make them too small. (5) A good random-number generator is essential; passing one test proves nothing.
