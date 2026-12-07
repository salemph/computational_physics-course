# Exercise 3 — Points per wavelength

**Question.** For the box ($L=1$), find the smallest $N$ that gives $E_{10}$ with relative error below $10^{-6}$; express it as points per wavelength and compare with the rule of thumb.

**Theory (prediction).** In the box, $\sin(k_h x)$ with the *discrete* wave number $k_h$ satisfies the Numerov recursion exactly and vanishes at $x=0$ and $x=L$ when $k_h = n\pi/L$. Hence the numerical eigenvalue obeys $k_h(E) = n\pi/L$ exactly. Using the dispersion relation of Part I (the exact solution of the constant-coefficient recurrence [4, ch. 2]), $k_h = k[1+(kh)^4/480]$, the numerical $k$ is too small by the factor $1-(kh)^4/480$ and, since $E\propto k^2$,

$$
\frac{E_n^{\text{num}} - E_n}{E_n} \approx -\frac{(kh)^4}{240},\qquad kh = \frac{2\pi}{P},
$$

where $P = \lambda/h$ is the number of grid points per wavelength. Setting this equal to $10^{-6}$:

$$
P = \frac{2\pi}{(240\times10^{-6})^{1/4}} = \frac{2\pi}{0.1245} \approx 50.5 .
$$

The numerical energy is always **below** the exact one (as in the table of Problem 1).

**Results.** For $n=10$ the wavelength is $\lambda = 2L/n = 0.2$.

| N | kh | relative error of $E_{10}$ | $(kh)^4/240$ |
|---:|---:|---:|---:|
| 40 | 0.785 | 1.622e-03 | 1.585e-03 |
| 100 | 0.314 | 4.074e-05 | 4.059e-05 |
| 200 | 0.157 | 2.539e-06 | 2.537e-06 |
| 252 | 0.125 | 1.007e-06 | — |
| **254** | **0.124** | **9.757e-07** | 9.751e-07 |

**$N_{\min} = 254$**, i.e. $h = 0.00394$, **50.8 points per wavelength**. The same criterion is independent of $n$, as the theory says:

| n | N_min | points per wavelength |
|---:|---:|---:|
| 1 | 26 | 52.0 |
| 2 | 52 | 52.0 |
| 5 | 128 | 51.2 |
| 10 | 254 | 50.8 |
| 20 | 506 | 50.6 |

```{figure} /numerov/_img/exercises-ex3.png
:alt: Exercise 3. Relative error of E10 versus points per wavelength; the formula (kh)^4/240 (dashed) coincides with the computation.
:width: 72%
:align: center

Exercise 3. Relative error of $E_{10}$ versus points per wavelength; the formula $(kh)^4/240$ (dashed) coincides with the computation.
```

**Comparison with the rule of thumb.** The rule "20–30 points per wavelength" [5; 6] of Part I gives relative errors of $(2\pi/20)^4/240 = 4.1\times10^{-5}$ to $(2\pi/30)^4/240 = 8.0\times10^{-6}$: it is adequate for 4–5 significant digits. For $10^{-6}$ one needs about **51 points per wavelength**; in general $P \approx 2\pi\,(240\,\varepsilon)^{-1/4}$ for a target relative error $\varepsilon$ — doubling the accuracy demand costs only a factor $2^{1/4} = 1.19$ in grid points, the benefit of a fourth-order method.

**Program.** Exercise 3 is solved by its own self-contained program `ex03.py` (run it with `python3 ex03.py`, or press **Run** below).

```{runcode} python
:file: numerov/exercises/ex03.py
```

## References for this exercise

[4] S. Elaydi, *An Introduction to Difference Equations*, 3rd ed., Springer (2005).

[5] J. M. Thijssen, *Computational Physics*, 2nd ed., Cambridge University Press (2007).

[6] P. Giannozzi, *Numerical Methods in Quantum Mechanics*, lecture notes, University of Udine (updated yearly).
