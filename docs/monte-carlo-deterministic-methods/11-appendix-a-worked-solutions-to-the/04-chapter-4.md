# Chapter 4

**4.1 Asymptotic flux.** For hydrogen ($\alpha = 0$) without absorption, Eq. (4.1) reads $F(E) = \int_{E}^{\infty}F(E\prime)\, dE\prime/E\prime$ for $E$ well below the source. Trying $F = S_{0}/E$: $\int_{E}^{\infty}S_{0}E\prime^{- 2}dE\prime = S_{0}/E$. ✓. With $u = \ln\left( E_{s}/E \right)$, $\phi(u) = E\phi(E) = F(E)E/\Sigma_{t} = S_{0}/\Sigma_{t}$: constant per unit lethargy.

*Program:* `exercises/ex4_1.py` (self-contained; `python3 ex4_1.py`).

```{runcode} python
:file: mc/code/exercises/ex4_1.py
```

**4.2 Area conservation and** $I_{\infty}$**.** $\int\psi\, dx = \frac{\xi}{2\sqrt{\pi}}\int\int\frac{e^{- \xi^{2}(x - y)^{2}/4}}{1 + y^{2}}dy\, dx = \int\frac{dy}{1 + y^{2}} \cdot \frac{\xi}{2\sqrt{\pi}}\int e^{- \xi^{2}s^{2}/4}ds = \pi \cdot 1$, independent of $\xi$ (Fubini). Hence $I_{\infty} = \int\sigma_{\gamma}\frac{dE}{E} \approx \frac{\sigma_{0}\Gamma_{\gamma}}{\Gamma E_{0}}\int\psi\, dE = \frac{\sigma_{0}\Gamma_{\gamma}}{\Gamma E_{0}}\frac{\Gamma}{2}\pi = \frac{\pi\sigma_{0}\Gamma_{\gamma}}{2E_{0}} = 128.5$ b, against 128.34 b computed over 4–50 eV (the 0.1% difference is the part of the Lorentzian tail outside the window and the $\sqrt{E_{0}/E}$ factor).

*Program:* `exercises/ex4_2.py` (self-contained; `python3 ex4_2.py`).

```{runcode} python
:file: mc/code/exercises/ex4_2.py
```

**4.3 Practical width.** $\Gamma_{p} = \Gamma\sqrt{\sigma_{0}/\sigma_{b}}$: for $\sigma_{b} = 20.6$ b, $\Gamma_{p} = 0.83$ eV; for $\sigma_{b} = 1010.6$ b, $\Gamma_{p} = 0.119$ eV. The energy lost in a collision with U-238 is up to $\left( 1 - \alpha_{U} \right)E_{0} = 0.111$ eV, with hydrogen up to $E_{0} = 6.7$ eV. At low dilution $\Gamma_{p} \gg 0.111$ eV: the absorber is “infinitely heavy” on the scale of the resonance — **WR**. At $\sigma_{d} = 1000$ b, $\Gamma_{p} \approx 0.12$ eV is comparable with the U-238 energy loss: neither limit is exact, and indeed NR and WR bracket the reference in Table 4.1 (0.96865 and 0.96774 against 0.96787). For both, hydrogen scattering is “narrow” ($\Gamma_{p} \ll 6.7$ eV).

*Program:* `exercises/ex4_3.py` (self-contained; `python3 ex4_3.py`).

```{runcode} python
:file: mc/code/exercises/ex4_3.py
```

**4.4 Why MC and the deterministic solution must agree.** Both solve Eq. (4.1) exactly for the same cross-section table — Monte Carlo by sampling, the recurrence (4.7) by quadrature converged to $10^{- 6}$; NR and WR change the equation. To resolve a difference of 0.0002 at $3\sigma$ with $p = 0.779$: $\sigma = 6.7 \times 10^{- 5} = \sqrt{p(1 - p)/N}$, so $N \approx 3.9 \times 10^{7}$ histories.

*Program:* `exercises/ex4_4.py` (self-contained; `python3 ex4_4.py`).

```{runcode} python
:file: mc/code/exercises/ex4_4.py
```

**4.5 Doppler coefficient.** $\frac{1}{p}\frac{\Delta p}{\Delta T} = \frac{0.90676 - 0.91537}{0.91537 \times 700\ K} = - 1.34 \times 10^{- 5}$ K$^{- 1}$ at $\sigma_{d} = 100$ b: negative, as required for a stable reactor; real fuel adds hundreds of resonances, giving the familiar few pcm/K.

*Program:* `exercises/ex4_5.py` (self-contained; `python3 ex4_5.py`).

```{runcode} python
:file: mc/code/exercises/ex4_5.py
```
