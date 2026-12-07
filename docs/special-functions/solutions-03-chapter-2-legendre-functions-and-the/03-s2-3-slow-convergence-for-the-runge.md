# S2.3 — Slow convergence for the Runge function

If $f$ is analytic inside the Bernstein ellipse $E_\rho$ (foci $\pm1$, sum of semi-axes $\rho$), the $n$-point Gauss error decays like $\rho^{-2n}$ [2]. $f = 1/(1+25x^2)$ has poles at $z = \pm i/5$; for $z = iy$ the ellipse through $z$ has $\rho = |z + \sqrt{z^2-1}| = y + \sqrt{1+y^2} = 0.2 + \sqrt{1.04} = 1.2198$. Hence error $\approx \rho^{-2n}$: $1.25\times10^{-7}$ at $n = 40$, against the computed $1.29\times10^{-7}$; the ratio error$/\rho^{-2n}$ stays at 1.02–1.03 from $n = 10$ to 80.

```{runcode} python
:file: special-functions/exercises/ch2_ex3.py
```
