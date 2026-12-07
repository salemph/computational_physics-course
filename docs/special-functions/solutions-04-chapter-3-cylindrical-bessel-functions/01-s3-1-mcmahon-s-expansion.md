# S3.1 — McMahon's expansion

For $J_0$ ($\mu = 0$): $j_{0,s} \approx \beta + \frac{1}{8\beta} - \frac{124}{3(8\beta)^3}$, $\beta = (s-\frac14)\pi$. One-term errors $4.9\times10^{-2}$, $8.4\times10^{-3}$, $2.0\times10^{-3}$ for $s = 1, 5, 20$; two-term $4.4\times10^{-3}$, $2.4\times10^{-5}$, $3.4\times10^{-7}$; three-term $1.8\times10^{-3}$, $3.2\times10^{-7}$, $2.7\times10^{-10}$. Each term gains a factor of order $\beta^{-2}$: an asymptotic expansion in $1/\beta$, excellent for large $s$ and a good Newton start even for $s = 1$.

```{runcode} python
:file: special-functions/exercises/ch3_ex1.py
```
