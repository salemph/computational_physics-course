# Exercise 1 — Order from two grids

**Question.** Using the Problem 1, Part A table, compute $p=\log_2[\varepsilon(h)/\varepsilon(h/2)]$ for every pair of rows and explain the last value (17.6).

**Prediction.** For a fourth-order method [1; 2] $\varepsilon(h) \approx C h^4$, so $\varepsilon(h)/\varepsilon(h/2) = 16$ and $p = 4$, as long as round-off is negligible.

**Results** (the table was extended by two more halvings to show what happens next):

| N → 2N | ε(h) | ε(h/2) | ratio | p |
|---|---:|---:|---:|---:|
| 25 → 50 | 1.554e-02 | 1.011e-03 | 15.4 | 3.94 |
| 50 → 100 | 1.011e-03 | 6.285e-05 | 16.1 | 4.01 |
| 100 → 200 | 6.285e-05 | 3.924e-06 | 16.0 | 4.00 |
| 200 → 400 | 3.924e-06 | 2.455e-07 | 16.0 | 4.00 |
| 400 → 800 | 2.455e-07 | 1.533e-08 | 16.0 | 4.00 |
| 800 → 1600 | 1.533e-08 | 9.503e-10 | 16.1 | 4.01 |
| 1600 → 3200 | 9.503e-10 | 5.401e-11 | **17.6** | **4.14** |
| 3200 → 6400 | 5.401e-11 | 2.180e-10 | 0.25 | −2.01 |
| 6400 → 12800 | 2.180e-10 | 1.509e-09 | 0.14 | −2.79 |

**Explanation of 17.6.**

* The first pair gives 3.94 because $h=0.4$ ($kh = 0.8$) is not yet in the asymptotic regime: higher-order terms $h^6, h^8$ still contribute.
* From $N=50$ to $N=1600$ the value is 4.00 ± 0.01 — the theoretical order.
* Extrapolating the clean $h^4$ law from $N=200$ predicts $\varepsilon(N{=}3200) = 5.99\times10^{-11}$; the computed value is $5.40\times10^{-11}$. The measured error is *smaller* than the truncation error because the accumulated round-off error (of size $10^{-11}$ here, with a random sign) happens to partially cancel it. The ratio is therefore artificially large (17.6 instead of 16).
* One more halving confirms the diagnosis: the error *increases* ($p<0$). Below $h\approx 3\times10^{-3}$ the round-off error, which grows roughly like $\epsilon/h^2$ for a second-order recursion [3, ch. 1–2], dominates. A ratio larger than 16 is thus the first warning sign that the round-off floor has been reached; the optimum step for this problem is $h \approx 3\times10^{-3}$.

**Program.** Exercise 1 is solved by its own self-contained program `ex01.py` (run it with `python3 ex01.py`, or press **Run** below).

```{runcode} python
:file: numerov/exercises/ex01.py
```

## References for this exercise

[1] J. M. Blatt, "Practical points concerning the solution of the Schrödinger equation", *Journal of Computational Physics* **1**, 382–396 (1967).

[2] L. F. Richardson and J. A. Gaunt, "The deferred approach to the limit", *Philosophical Transactions of the Royal Society A* **226**, 299–361 (1927).

[3] N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM (2002).
