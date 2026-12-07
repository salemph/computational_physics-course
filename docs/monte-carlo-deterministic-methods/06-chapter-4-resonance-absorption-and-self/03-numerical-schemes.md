# 4.3 (c) Numerical schemes

```{figure} /monte-carlo-deterministic-methods/_img/media-rId141.png
:alt: Monte Carlo and deterministic schemes for resonance absorption (resonance.py / resonance.f90).
:width: 80%
:align: center

Monte Carlo and deterministic schemes for resonance absorption (resonance.py / resonance.f90).
```

-   **Cross-section table:** 25 001 points, $\Delta u = 1.0 \times 10^{- 4}$ (about 37 points across the resonance width); $\psi$ by the trapezoid rule with 4001 points over $\pm 12/\xi$.
-   **Monte Carlo:** analog collision-by-collision slowing down, one random number for the collision type and one for the outgoing energy.
-   **Deterministic:** the recurrence (4.7), then $p = 1 - \int\left( \sigma_{\gamma}/\sigma_{t} \right)F\, dE$.
-   **NR, WR:** Eqs. (4.4)–(4.5) by the trapezoid rule in lethargy.
