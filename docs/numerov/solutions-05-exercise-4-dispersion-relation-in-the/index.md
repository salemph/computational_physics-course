# Exercise 4 — Dispersion relation in the scattering problem

**Question.** Replace $e^{ikx}$ by $e^{ik_hx}$ in the starting values and in the extraction of $A, B$ (Problem 2). Does the error decrease? Why?

**Prediction.** In the free regions $V=0$ the *discrete* solutions [4, ch. 2] of the Numerov recursion are exactly $e^{\pm ik_hx}$. With $e^{ik_hx}$ the right boundary is an exact transmitted discrete wave and the decomposition on the left is exact, so the free regions contribute *no* error and the result should not depend on the padding length. With $e^{ikx}$ the two starting values contain a tiny admixture of the reflected discrete wave, of relative size $\sim (k_h-k)/k \sim (kh)^4/480$. Two arguments suggest that the gain will be small: (i) $T = 1/|A|^2$ depends only on moduli, so the accumulated phase error $k^5h^4X/480$ cancels; (ii) the $(kh)^4/480$ coefficient is small compared with the error committed inside the barrier.

**Method.** `scatter(..., use_kh=True)` computes $k_h = \arccos\!\big[(1-\tfrac{5}{12}(kh)^2)/(1+\tfrac{1}{12}(kh)^2)\big]/h$ and uses it in both the start and the $2\times2$ extraction. The corrected discontinuity treatment of Problem 2 is used in all runs.

**Results** ($V_0=5$, $a=1$):

| h | E=2, pad 2: $e^{ikx}$ | E=2, pad 2: $e^{ik_hx}$ | E=8, pad 2: $e^{ikx}$ | E=8, pad 2: $e^{ik_hx}$ | E=8, pad 20: $e^{ikx}$ | E=8, pad 20: $e^{ik_hx}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 8.41e-06 | 8.59e-06 | 3.12e-04 | 2.89e-04 | 3.19e-04 | 2.89e-04 |
| 0.05 | 5.40e-07 | 5.52e-07 | 2.10e-05 | 1.98e-05 | 2.16e-05 | 1.98e-05 |
| 0.025 | 3.43e-08 | 3.50e-08 | 1.34e-06 | 1.28e-06 | 1.38e-06 | 1.28e-06 |
| 0.0125 | 2.16e-09 | 2.20e-09 | 8.45e-08 | 8.09e-08 | 8.71e-08 | 8.09e-08 |
| 0.00625 | 1.36e-10 | 1.39e-10 | 5.29e-09 | 5.08e-09 | 5.46e-09 | 5.08e-09 |

```{figure} /numerov/_img/exercises-ex4.png
:alt: Exercise 4. The four curves for each energy practically coincide: replacing k by kh does not change the convergence.
:width: 100%
:align: center

Exercise 4. The four curves for each energy practically coincide: replacing $k$ by $k_h$ does not change the convergence.
```

**Answer.** The error changes by only −8 % to +2 %, and the order remains 4. With $e^{ik_hx}$ the result becomes **exactly independent of the padding length** (identical digits for padding 2 and 20), which confirms that the free regions are now treated exactly; with $e^{ikx}$ a 2–10 % padding dependence remains. The error does not decrease substantially because:

1. **$T$ is phase-insensitive.** The dominant consequence of $k\neq k_h$ is a phase error, which cancels in $|A|^2$ and $|B|^2$.
2. **The error lives in the barrier.** The remaining $O(h^4)$ error comes from integrating through the region $0<x<a$, where $\psi$ changes rapidly (evanescent or short-wavelength) and from the edge treatment — the boundary treatment cannot remove it.

The modification is still good practice: it makes the result independent of where the computational box ends.

**Program.** Exercise 4 is solved by its own self-contained program `ex04.py` (run it with `python3 ex04.py`, or press **Run** below).

```{runcode} python
:file: numerov/exercises/ex04.py
```

## References for this exercise

[4] S. Elaydi, *An Introduction to Difference Equations*, 3rd ed., Springer (2005).
