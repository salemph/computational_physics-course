# S4.2 — Where the upward recurrence fails

$j_l$ and $y_l$ satisfy the same recurrence. A round-off error of relative size $u$ (unit round-off, $1.1\times10^{-16}$) made at the start is a combination of both solutions; the $y_l$ part grows relative to $j_l$ by $|y_l/j_l|$. Hence the relative error of upward $j_l$ is $\approx u\,|y_l(x)/j_l(x)|$, small while $l < x$ and growing explosively once $l > x$ ($j_l$ is minimal, $y_l$ dominant). For $l = 10$, $x = 2$: $|y_{10}/j_{10}| = 5.2\times10^{12}$, prediction $5.8\times10^{-4}$, observed $1.8\times10^{-4}$; for $l = 20$ the upward result is wrong by $10^{20}$. At $x = 10$ the error stays below $10^{-12}$ up to $l = 15$.

```{runcode} python
:file: special-functions/exercises/ch4_ex2.py
```
