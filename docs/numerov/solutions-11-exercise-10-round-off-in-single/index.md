# Exercise 10 — Round-off in single precision

**Question.** Repeat the $E_0$ study of Problem 3 in single precision (Fortran `real(4)`) and locate the new optimum $h$.

**Theory (prediction)** [3, ch. 1–2; 16]. Total error $\approx A h^4 + B\epsilon/h^2$. Minimising, $h_{\text{opt}} = (B\epsilon/2A)^{1/6} \propto \epsilon^{1/6}$ and $\varepsilon_{\min} \propto \epsilon^{2/3}$. With the IEEE 754 [12] unit round-offs $\epsilon_{\text{single}}/\epsilon_{\text{double}} = 1.19\times10^{-7}/2.22\times10^{-16} = 5.4\times10^{8}$:

* $h_{\text{opt}}$ should grow by $(5.4\times10^8)^{1/6} = 28.5$;
* $\varepsilon_{\min}$ should grow by $(5.4\times10^8)^{2/3} = 6.6\times10^5$.

**Method.** One Fortran source (`ex10_precision.F90`) with the working kind `wp` set by the preprocessor [17], compiled twice: `-DWP=4` (single) and `-DWP=8` (double). Two-sided Numerov, discrete-Wronskian matching, bisection carried down to machine precision, box $[-6,6]$.

**Results.**

| N | h | \|E₀−0.5\| single | \|E₀−0.5\| double |
|---:|---:|---:|---:|
| 12 | 1.0 | 4.96e-03 | 4.96e-03 |
| 24 | 0.5 | 2.52e-04 | 2.53e-04 |
| 48 | 0.25 | 1.72e-05 | 1.54e-05 |
| **96** | **0.125** | **7.63e-06** | 9.56e-07 |
| 192 | 0.0625 | 3.05e-05 | 5.96e-08 |
| 384 | 0.03125 | 1.83e-04 | 3.73e-09 |
| 768 | 0.015625 | 0 (lucky) | 2.32e-10 |
| 1536 | 0.0078125 | 0 (lucky) | **1.09e-11** |
| 3072 | 0.0039 | 1.53e-03 | 1.46e-11 |
| 6144 | 0.0020 | 8.85e-03 | 5.82e-11 |
| 12288 | 0.00098 | 3.39e-03 | 2.33e-10 |
| 24576 | 0.00049 | fails (no sign change) | 9.31e-10 |
| 49152 | 0.00024 | fails | 3.73e-09 |

```{figure} /numerov/_img/exercises-ex10.png
:alt: Exercise 10. Error of E0 in single and double precision. Right branches: truncation (h^4); left branches: round-off (proptoepsilon/h^2). The two exact zeros of the single-precision
:width: 72%
:align: center

Exercise 10. Error of $E_0$ in single and double precision. Right branches: truncation ($h^4$); left branches: round-off ($\propto\epsilon/h^2$). The two exact zeros of the single-precision run (triangles) are accidental.
```

**Answer.**

* **Single precision:** optimum $h \approx 0.125$ ($N=96$, i.e. 8 points per unit length), best error $7.6\times10^{-6}$. Below $h\approx0.004$ the matching function is pure noise and the bisection no longer even finds a sign change.
* **Double precision:** optimum $h\approx 0.008$, best error $1.1\times10^{-11}$; to the left of the optimum the error grows by a factor 4 per halving of $h$ — exactly the $\epsilon/h^2$ law.
* **Comparison with the prediction:** the measured ratio of optimal steps is $0.125/0.0078 = 16$ (predicted 28.5 — on a grid of factor-2 steps this is within one step), and the ratio of minimum errors is $7.6\times10^{-6}/1.1\times10^{-11} = 7\times10^5$ (predicted $6.6\times10^5$). The $\epsilon^{2/3}$ law is confirmed remarkably well.
* The two runs coincide for $h \ge 0.5$: there the truncation error dominates and precision is irrelevant.
* The two "exact" single-precision results ($E_0 = 0.5$ exactly at $N=768, 1536$) are accidents of rounding to the nearest representable float and must not be mistaken for convergence — a good reason to always look at the *trend* of the error, not individual values.

**Practical lesson.** In single precision Numerov cannot deliver more than about 5 significant digits, whatever the grid; refining beyond $h\approx0.1$ makes the result *worse*. Scientific Numerov codes should always use double precision, and Richardson extrapolation from two moderately fine grids is preferable to brute-force refinement.

**Programs.** Exercise 10 uses one Fortran source compiled twice (`gfortran -O2 -cpp -DWP=4 ex10_precision.F90` for single and `-DWP=8` for double precision; in the cell below, change the flag to switch precision) and a plotting script that reads the two `.dat` files.

```{runcode} fortran
:file: numerov/exercises/ex10_precision.F90
:flags: -O2 -cpp -DWP=4
```

```{runcode} python
:file: numerov/exercises/ex10_plot.py
```

## References for this exercise

[3] N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM (2002).

[12] IEEE Std 754-2019, *IEEE Standard for Floating-Point Arithmetic*, IEEE (2019).

[16] D. Goldberg, "What every computer scientist should know about floating-point arithmetic", *ACM Computing Surveys* **23**, 5–48 (1991).

[17] M. Metcalf, J. Reid and M. Cohen, *Modern Fortran Explained: Incorporating Fortran 2018*, Oxford University Press (2018).
