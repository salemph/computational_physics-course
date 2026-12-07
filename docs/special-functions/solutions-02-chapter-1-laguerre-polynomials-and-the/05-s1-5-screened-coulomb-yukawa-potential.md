# S1.5 — Screened Coulomb (Yukawa) potential

Near the origin $V = -e^{-r/D}/r = -\frac1r + \frac1D - \frac{r}{2D^2} + \dots$: a Coulomb potential raised by $1/D$, so $k^2 = 2(E - 1/D) + 2/r + \dots$ and the Coulomb Frobenius series at the shifted energy $E\to E - 1/D$ is a natural first start. It gives $E(0.02) = -0.40704107$, $E(0.01) = -0.40704420$, $E(0.005) = -0.40704468$ and the Richardson value $-0.40704441$: converged in $h$, but $1.4\times10^{-5}$ too high. The neglected $r/(2D^2)$ term makes the starting values slightly wrong at the fixed $r_s$; this start error does not depend on $h$ (the start fault of Part 0), and Richardson extrapolation cannot remove it. The cure is the exact series of the Yukawa potential: with $e^{-r/D}/r = \sum_j c_j r^{j-1}$, $c_j = (-1/D)^j/j!$, the recurrence is $k(k+2l+1)a_k = -2\sum_{j\ge0}c_ja_{k-1-j} - 2Ea_{k-2}$. Then $E(0.02) = -0.40705803$, $E(0.01) = -0.40705803$: $E_0 = -0.4070580$, in agreement with the tabulated $-0.407058$ [1]. (Unscreened: $-0.5$; first-order perturbation theory $-0.5+1/D = -0.4$.)

```{runcode} python
:file: special-functions/exercises/ch1_ex5.py
```
