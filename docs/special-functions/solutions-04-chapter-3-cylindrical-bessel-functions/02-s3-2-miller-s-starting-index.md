# S3.2 — Miller's starting index

Starting at $M$ with $f_{M+1} = 0$, the computed $f_n$ contains a small admixture of $Y_n$ that decays downwards; the relative error of $J_5(10)$ falls from $8\times10^{-1}$ ($M = 8$) to $1.8\times10^{-13}$ ($M = 30$) and $4.2\times10^{-15}$ ($M = 32$). So $M = 32$ is the smallest even start with error $< 10^{-13}$. The Numerical-Recipes rule $M = 2[(n+\sqrt{40n})/2] = 18$ gives only $5.5\times10^{-5}$: it is designed for $x < n$, whereas here $x = 10 > n = 5$, and the start must lie well above $x$ ($M \approx x + \sqrt{40x} + 10 \approx 30$).

```{runcode} python
:file: special-functions/exercises/ch3_ex2.py
```
