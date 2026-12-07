# 4.6 (f) Normalisation, eigen-structure, error and convergence

**Normalisation.** All results are per source neutron; $p$ is a probability, so the Monte Carlo score is Bernoulli and $\sigma = \sqrt{p(1 - p)/N}$.

**Self-shielding seen directly.** The deterministic collision density, multiplied by $E$ and normalised above the resonance, shows the flux depression: deep and wide at $\sigma_{d} = 10$ b, almost absent at 1000 b.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId150.png
:alt: Energy self-shielding: the collision density in the resonance at three dilutions.
:width: 80%
:align: center

Energy self-shielding: the collision density in the resonance at three dilutions.
```

**Which approximation, when.** The figure and Table 4.1 reproduce the textbook rule \[3, Ch. 8 §II\]. For the low-lying 6.67 eV resonance the practical width at low dilution is far larger than the energy lost in a collision with U-238, so **WR is accurate** (error ≤ 0.0002 in $p$ at all dilutions here) while **NR is 10% wrong at** $\sigma_{d} = 10$ **b**; NR becomes accurate only when dilution makes the resonance effectively narrow. For high-lying, narrow resonances the ranking reverses.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId153.png
:alt: Absorption probability 1-p against dilution at 300 K: Monte Carlo, deterministic, NR and WR.
:width: 80%
:align: center

Absorption probability 1-p against dilution at 300 K: Monte Carlo, deterministic, NR and WR.
```

**Doppler coefficient.** Raising $T$ from 300 to 1000 K lowers $p$ at every dilution (e.g. 0.91537 → 0.90676 at 100 b): the broadened resonance is less self-shielded and absorbs more. This is the physical origin of the prompt negative fuel-temperature coefficient \[3, Eq. 8-115\].

**Bondarenko curves.** The NR-weighted group capture cross section (4–10 eV) rises from 3.8 b at $\sigma_{0} = 1$ b to 126–136 b at $10^{5}$ b; at $10^{5}$ b the curve has not yet reached infinite dilution (the 0 K peak, 22 300 b, is still a fifth of the background), which is why the high-$\sigma_{0}$ values still differ with temperature.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId156.png
:alt: Bondarenko self-shielding curves for the 4–10 eV group at three temperatures.
:width: 80%
:align: center

Bondarenko self-shielding curves for the 4–10 eV group at three temperatures.
```

**Convergence.** Deterministic: second-order trapezoid in lethargy, already converged to $10^{- 6}$. Monte Carlo: $N^{- 1/2}$, $\sigma(p) = 1.6$–$4.2 \times 10^{- 4}$ for $10^{6}$ histories.
