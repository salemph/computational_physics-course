# S4.5 — Partial-wave check

Take the modulus squared of $e^{ikz} = \sum_l i^l(2l+1)j_l(kr)P_l(\cos\theta)$ and average over $\cos\theta$; with $\frac12\int_{-1}^1P_lP_{l'}\,d\mu = \delta_{ll'}/(2l+1)$: $1 = \sum_l(2l+1)j_l(kr)^2$. Because $j_l(x) \approx x^l/(2l+1)!!$ for $l \gg x$, the terms die out once $l$ exceeds $x$ (the classical impact parameter $l \approx kr$). For $x = 5$ the defect $1-\sum$ is $2.1\times10^{-7}$ at $L = 10$ and $10^{-14}$ at $L = 15$; for $x = 30$ it is $1.3\times10^{-4}$ ($L = 35$), $5.4\times10^{-8}$ ($L = 40$) and round-off at $L = 50$. (Computed with Miller's algorithm; upward recurrence would fail for $l > x$, S4.2.)

```{runcode} python
:file: special-functions/exercises/ch4_ex5.py
```
