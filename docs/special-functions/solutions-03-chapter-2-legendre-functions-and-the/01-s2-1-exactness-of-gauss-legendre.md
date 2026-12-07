# S2.1 — Exactness of Gauss–Legendre quadrature

The proof is that of S1.1 with $P_n$ and weight 1. For $x^{2n}$ the error is $\frac{2^{2n+1}(n!)^4}{(2n+1)[(2n)!]^3}f^{(2n)} = \frac{2^{2n+1}(n!)^4}{(2n+1)[(2n)!]^2}$. With $n = 30$: $x^{58}$ is integrated to $3.5\times10^{-17}$ (round-off). The first non-exact power, $x^{60}$, has the theoretical error $2^{61}(30!)^4/[61\,(60!)^2] = 2.7\times10^{-18}$, below round-off; the failure becomes visible only at $x^{70}$ ($3\times10^{-14}$).

```{runcode} python
:file: special-functions/exercises/ch2_ex1.py
```
