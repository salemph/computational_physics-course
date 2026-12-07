# Exercise 6 — Smooth barrier

**Question.** Replace the square barrier by $V(x) = V_0/\cosh^2(x/w)$, whose exact $T$ is known; show that no correction is needed to obtain fourth order.

**Exact result** (Pöschl–Teller / Eckart barrier [9; 10, §25]) for $\hbar=m=1$ and $8V_0w^2>1$:

$$
T(E) = \frac{\sinh^2(\pi k w)}{\sinh^2(\pi k w) + \cosh^2\!\left(\frac{\pi}{2}\sqrt{8V_0w^2-1}\right)}, \qquad k=\sqrt{2E},
$$

($\cosh^2 \to \cos^2(\frac{\pi}{2}\sqrt{1-8V_0w^2})$ when $8V_0w^2<1$). Parameters: $V_0=5$, $w=0.5$ ($8V_0w^2 = 10$), computational box $[-12,12]$, where $V(\pm12) = 3\times10^{-20}$ is negligible.

**Prediction.** $V$ is analytic, so $\psi$ and all its derivatives are continuous; the Taylor expansions behind Numerov hold everywhere and the plain scheme should be fourth order with no special treatment.

**Results.** Plain Numerov, no edge nodes, no correction:

| E | T Numerov (h = 0.01) | T exact | \|ΔT\| | R+T−1 |
|---:|---:|---:|---:|---:|
| 1 | 0.0066549324 | 0.0066549324 | 3.6e-12 | 8.2e-13 |
| 3 | 0.1505171785 | 0.1505171781 | 3.7e-10 | 1.8e-13 |
| 5 | 0.6247014391 | 0.6247014405 | 1.4e-09 | 1.8e-13 |
| 8 | 0.9585694821 | 0.9585694818 | 2.5e-10 | 2.6e-13 |

| h | \|ΔT\|, E = 2 | ratio | \|ΔT\|, E = 8 | ratio |
|---:|---:|---:|---:|---:|
| 0.1 | 1.40e-06 | — | 4.95e-06 | — |
| 0.05 | 8.83e-08 | 15.9 | 5.02e-08 | 98.6 |
| 0.025 | 5.54e-09 | 15.9 | 4.85e-09 | 10.4 |
| 0.0125 | 3.47e-10 | 16.0 | 5.49e-10 | 8.8 |
| 0.00625 | 2.18e-11 | 15.9 | 4.17e-11 | 13.2 |
| 0.003125 | 1.33e-12 | 16.4 | 4.74e-12 | 8.8 |
| **order** | **3.99** | | **4.02** | |

```{figure} /numerov/_img/exercises-ex6.png
:alt: Exercise 6. (a) Transmission through the smooth barrier; (b) plain Numerov converges with slope 4 without any correction.
:width: 100%
:align: center

Exercise 6. (a) Transmission through the smooth barrier; (b) plain Numerov converges with slope 4 without any correction.
```

**Answer.** The fitted orders are 3.99 and 4.02: **no correction is needed**. Compare with the square barrier, where the uncorrected scheme was second order. For $E=8$ the individual ratios scatter (98.6, 10.4, …) because the error is a sum of several $h^4$ contributions of different sign that partly cancel at some $h$; the overall slope is still 4. The maximum error over $0<E<15$ at $h=0.01$ is $2.6\times10^{-9}$. Lesson: the loss of order in Problem 2 was caused by the *discontinuity of the potential*, not by the scattering formulation.

**Program.** Exercise 6 is solved by its own self-contained program `ex06.py` (run it with `python3 ex06.py`, or press **Run** below).

```{runcode} python
:file: numerov/exercises/ex06.py
```

## References for this exercise

[9] G. Pöschl and E. Teller, "Bemerkungen zur Quantenmechanik des anharmonischen Oszillators", *Zeitschrift für Physik* **83**, 143–151 (1933).

[10] L. D. Landau and E. M. Lifshitz, *Quantum Mechanics (Non-relativistic Theory)*, 3rd ed., Pergamon (1977).
