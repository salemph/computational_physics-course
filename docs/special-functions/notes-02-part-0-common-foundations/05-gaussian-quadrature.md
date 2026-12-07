# Gaussian quadrature

The zeros of orthogonal polynomials are the nodes of Gaussian quadrature: an $n$-point rule $\int w(x)f(x)\,dx \approx \sum_i w_i f(x_i)$ is exact for polynomials of degree $\le 2n-1$ [2, §3.5(v); 21]. Nodes are found either by Newton's method on $p_n$ with good initial guesses, or as eigenvalues of the symmetric tridiagonal Jacobi matrix built from the recurrence coefficients [22]. We use Newton (in both languages) and Golub–Welsch (Python) as an independent check. Gauss rules converge **exponentially** for analytic integrands [23] — a property we use both as a verification and as an example of error analysis.

```{figure} /special-functions/_img/figures-flow_gauss.png
:alt: Logic chart of the Gauss-rule generator.
:width: 45%
:align: center

Logic chart of the Gauss-rule generator.
```
