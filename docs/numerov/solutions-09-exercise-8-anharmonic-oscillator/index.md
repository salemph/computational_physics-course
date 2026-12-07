# Exercise 8 — Anharmonic oscillator

**Question.** Use the Problem 3 code for $V = x^2/2 + \lambda x^4$, $\lambda = 0.1$; check against first-order perturbation theory $\Delta E_n = \frac{3\lambda}{4}(2n^2+2n+1)$ for small $\lambda$.

**First-order perturbation theory** [13, §5.1; 7, ch. 7]. With $x = (a+a^\dagger)/\sqrt2$, $\langle n|x^4|n\rangle = \frac{3}{4}(2n^2+2n+1)$, hence $\Delta E_n^{(1)} = \frac{3\lambda}{4}(2n^2+2n+1)$: coefficients 0.75, 3.75, 9.75 for $n=0,1,2$. For the ground state the series continues $E_0 = \frac12 + \frac34\lambda - \frac{21}{8}\lambda^2 + \frac{333}{16}\lambda^3 - \dots$ (an asymptotic, divergent series [14]).

**Method.** The Problem 3 module is imported unchanged and only its potential is replaced (`P3.V = lambda x: 0.5*x*x + lam*x**4`); box $[-6,6]$, $h=0.01$. As an **independent check**, the Hamiltonian is also diagonalised in a basis of 160 harmonic-oscillator states (`ho_basis_energies`).

**Results.**

| λ | n | E Numerov | E basis | (E − E⁽⁰⁾)/λ | 1st-order coef. |
|---:|---:|---:|---:|---:|---:|
| 1e-4 | 0 | 0.500074973732 | 0.500074973771 | 0.749737 | 0.75 |
| 1e-4 | 1 | 1.500374793721 | 1.500374793994 | 3.747937 | 3.75 |
| 1e-4 | 2 | 2.500974231527 | 2.500974232502 | 9.742315 | 9.75 |
| 1e-3 | 0 | 0.500747395535 | 0.500747395575 | 0.747396 | 0.75 |
| 1e-3 | 1 | 1.503729615426 | 1.503729615703 | 3.729615 | 3.75 |
| 1e-3 | 2 | 2.509674351733 | 2.509674352726 | 9.674352 | 9.75 |
| 1e-2 | 0 | 0.507256204483 | 0.507256204525 | 0.725620 | 0.75 |
| 1e-2 | 1 | 1.535648277992 | 1.535648278297 | 3.564828 | 3.75 |
| 1e-2 | 2 | 2.590845795041 | 2.590845796191 | 9.084580 | 9.75 |
| **0.1** | 0 | **0.559146327122** | 0.559146327184 | 0.591463 | 0.75 |
| **0.1** | 1 | **1.769502643379** | 1.769502643950 | 2.695026 | 3.75 |
| **0.1** | 2 | **3.138624305981** | 3.138624308498 | 6.386243 | 9.75 |

```{figure} /numerov/_img/exercises-ex8.png
:alt: Exercise 8. Energy shift divided by λ; the dotted lines are the first-order coefficients frac34(2n^2+2n+1), the dashed line the second-order result frac34-frac218lambda for n=0.
:width: 72%
:align: center

Exercise 8. Energy shift divided by λ; the dotted lines are the first-order coefficients $\frac34(2n^2+2n+1)$, the dashed line the second-order result $\frac34-\frac{21}{8}\lambda$ for $n=0$.
```

**Answer.**

* **Small λ.** $(E_n - E_n^{(0)})/\lambda$ tends to 0.75, 3.75, 9.75 as $\lambda\to0$ (at $\lambda=10^{-4}$: 0.7497, 3.7479, 9.7423). The deviation is linear in $\lambda$, as expected from the second-order term: for $n=0$, $\frac34 - \frac{21}{8}(10^{-3}) = 0.747375$, and adding the third-order term $\frac{333}{16}(10^{-3})^2$ gives 0.747396 — exactly the computed value.
* **λ = 0.1.** $E_0 = 0.5591463271$, in agreement with the basis diagonalisation to $6\times10^{-11}$ (the Numerov discretisation error at $h=0.01$). First-order perturbation theory gives 0.575 (+2.8 %); for $n=2$ it gives 3.475 instead of 3.1386 (+11 %), because the higher states extend to larger $|x|$ where $\lambda x^4$ is no longer small. Adding more terms does not help much (second order 0.54875, third order 0.56956): the perturbation series is asymptotic.
* **Practical remarks.** The Problem 3 code works unchanged because the turning-point estimate $\sqrt{2E}$ lies slightly outside the true turning point, which only places the matching node a little inside the forbidden region — harmless. A smaller box ($L=6$) is sufficient because the quartic term makes the wavefunctions decay faster.

**Program.** Exercise 8 is solved by its own self-contained program `ex08.py` (run it with `python3 ex08.py`, or press **Run** below).

```{runcode} python
:file: numerov/exercises/ex08.py
```

## References for this exercise

[7] D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press (2018).

[13] J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 2nd ed., Cambridge University Press (2017).

[14] C. M. Bender and T. T. Wu, "Anharmonic oscillator", *Physical Review* **184**, 1231–1260 (1969).
