# 4.8 Error analysis and convergence

```{figure} /special-functions/_img/python-ch4_partA_errors.png
:alt: (a) jl(1): the upward recurrence loses about one digit per step of l once l>x; Miller does not. (b) j3(x) from its closed trigonometric form: relative error grows like x^-7 for sma
:width: 100%
:align: center

(a) $j_l(1)$: the upward recurrence loses about one digit per step of $l$ once $l>x$; Miller does not. (b) $j_3(x)$ from its closed trigonometric form: relative error grows like $x^{-7}$ for small $x$ (the result is $\sim x^3$, the terms $\sim x^{-4}$).
```

| N | l=0 naive | l=0 Frobenius | l=1 naive | l=1 Frobenius | l=2 naive | l=2 Frobenius |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 1.25e-05 | 1.25e-05 | 9.37e-04 | 6.79e-05 | 1.57e-04 | 1.57e-04 |
| 40 | 7.83e-07 | 7.82e-07 | 1.13e-04 | 4.23e-06 | 9.76e-06 | 9.76e-06 |
| 80 | 4.89e-08 | 4.89e-08 | 1.38e-05 | 2.64e-07 | 6.10e-07 | 6.10e-07 |
| 160 | 3.05e-09 | 3.05e-09 | 1.71e-06 | 1.65e-08 | 3.81e-08 | 3.81e-08 |
| 320 | 2.71e-10 | 2.71e-10 | 2.13e-07 | 1.03e-09 | 2.38e-09 | 2.38e-09 |
| 640 | 3.40e-10 | 3.40e-10 | 2.66e-08 | 6.15e-11 | 1.48e-10 | 1.48e-10 |
| 1280 | 6.13e-10 | 6.13e-10 | 3.34e-09 | 1.53e-11 | 1.46e-11 | 8.76e-12 |
| **order** | **3.85** | **3.85** | **3.01** | **4.01** | **3.91** | **4.01** |

```{figure} /special-functions/_img/python-ch4_convergence.png
:alt: Spherical well: because u = rR is analytic, Frobenius values at the first nodes are enough; only the naive start for l=1 (where limrto0k^2uneq0) loses one order.
:width: 72%
:align: center

Spherical well: because $u = rR$ is analytic, Frobenius values at the first nodes are enough; only the naive start for $l=1$ (where $\lim_{r\to0}k^2u\neq0$) loses one order.
```

Observations:

* For $l=0$ the naive and Frobenius starts coincide: with $u_0=0$ the second start value only fixes the scale.
* The $l=0$ error stops decreasing at $\approx3\times10^{-10}$ and then grows: this is the **round-off floor** $\sim\epsilon N^2$ already met in Exercise 1 of the first course (the eigenvalue is determined by the sign of $u_N$, which is a small difference of large accumulated quantities).
* **Richardson** [24] ($l=1$): $E(1/80) = 10.095364013952$, $E(1/160) = 10.095364261698$, $E_R = 10.095364278214$, error $7.5\times10^{-13}$ (direct error on the finer grid: $1.7\times10^{-8}$).
* Compared with Chapter 3: same equation type, same method — but the spherical problem has no start fault because the Liouville transformation $u = rR$ keeps the solution analytic, whereas $u=\sqrt rR$ does not.
