# 1.1 The function

The **generalised (associated) Laguerre polynomials** $L_n^{(\alpha)}(x)$, $\alpha>-1$, are the polynomial solutions of

$$
x\,y'' + (\alpha + 1 - x)\,y' + n\,y = 0
$$

(Laguerre differential equation, [2, §18.8].)

Main properties [2, §18.3, §18.5, §18.9; 25, ch. 5; 14, §18.3; 12, ch. 22]:

* Rodrigues formula: $L_n^{(\alpha)}(x) = \dfrac{x^{-\alpha}e^{x}}{n!}\dfrac{d^n}{dx^n}\big(e^{-x}x^{n+\alpha}\big)$.
* Explicit sum: $L_n^{(\alpha)}(x) = \displaystyle\sum_{k=0}^{n} (-1)^k\binom{n+\alpha}{n-k}\frac{x^k}{k!}$.
* Orthogonality on $[0,\infty)$: $\displaystyle\int_0^\infty x^\alpha e^{-x} L_m^{(\alpha)}L_n^{(\alpha)}\,dx = \frac{\Gamma(n+\alpha+1)}{n!}\,\delta_{mn}$.
* Three-term recurrence: $(n+1)L_{n+1}^{(\alpha)} = (2n+1+\alpha-x)L_n^{(\alpha)} - (n+\alpha)L_{n-1}^{(\alpha)}$, $L_0=1$, $L_1 = 1+\alpha-x$.
* Derivative: $x\,\dfrac{d}{dx}L_n^{(\alpha)} = nL_n^{(\alpha)} - (n+\alpha)L_{n-1}^{(\alpha)}$.
* Generating function: $\sum_n L_n^{(\alpha)}(x)t^n = (1-t)^{-\alpha-1}e^{-xt/(1-t)}$.
* Zeros: $n$ real simple zeros in $(0, 4n+2\alpha+2)$; they are the nodes of Gauss–Laguerre quadrature.

```{figure} /special-functions/_img/python-ch1_functions.png
:alt: Laguerre polynomials and the orthonormal Laguerre functions e^-x/2Ln(x).
:width: 100%
:align: center

Laguerre polynomials and the orthonormal Laguerre functions $e^{-x/2}L_n(x)$.
```
