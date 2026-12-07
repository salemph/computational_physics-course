# S1.1 — Exactness of Gauss–Laguerre quadrature

Let $p$ be a polynomial of degree $\le 2n-1$. Divide by $L_n$: $p = q\,L_n + r$ with $\deg q,\deg r \le n-1$. Then $\int_0^\infty e^{-x}q L_n\,dx = 0$ by orthogonality ($L_n$ is orthogonal to every polynomial of lower degree), and $\sum_i w_i q(x_i)L_n(x_i) = 0$ because the nodes are the zeros of $L_n$. What remains, $\int e^{-x} r\,dx = \sum_i w_i r(x_i)$, holds because an $n$-point interpolatory rule is exact for degree $n-1$. So the rule is exact for $x^k e^{-x}$, $k \le 2n-1$. For $f = x^{2n}$ the error term $\frac{(n!)^2}{(2n)!}f^{(2n)}$ equals $(n!)^2$ exactly, so the relative error for $k = 2n$ is $(n!)^2/(2n)! = 1/\binom{2n}{n}$. For $n = 20$: $k = 39$ gives $3.7\times10^{-16}$ (round-off), $k = 40$ gives $1/\binom{40}{20} = 7.3\times10^{-12}$ — exactly the value computed.

```{runcode} python
:file: special-functions/exercises/ch1_ex1.py
```
