# Exercise 7 — One-sided shooting

**Question.** Modify Problem 3 to integrate from $-L$ to $+L$ and require $\psi_N = 0$. For which $L$ does the bisection still converge to $E_0$? Explain with fault no. 4.

**Method.** $\psi_0 = 0$, $\psi_1 = 10^{-10}$, Numerov from $-L$ to $+L$ with $h = 0.01$; bisection on the sign of $F(E)=\psi_N(E)$ in $[0.3, 0.7]$ (100 halvings).

**Results.**

| L | $E_0$ (one-sided) | \|E₀ − 0.5\| | $e^{L^2/2}$ |
|---:|---:|---:|---:|
| 3 | 0.500391082888 | 3.9e-04 | 9.0e+01 |
| 4 | 0.500000490818 | 4.9e-07 | 3.0e+03 |
| 5 | 0.500000000038 | 3.8e-11 | 2.7e+05 |
| 6 | 0.499999999961 | 3.9e-11 | 6.6e+07 |
| 8 | 0.499999999961 | 3.9e-11 | 7.9e+13 |
| 10 | 0.499999999961 | 3.9e-11 | 5.2e+21 |
| 15 | 0.499999999961 | 3.9e-11 | 7.2e+48 |
| 20 | 0.499999999961 | 3.9e-11 | 7.2e+86 |
| 30 | overflow (NaN) | — | — |

```{figure} /numerov/_img/exercises-ex7.png
:alt: Exercise 7. (a) The eigenvalue from one-sided shooting reaches the two-sided accuracy for Lge5. (b) The wavefunction at the converged energy, L=8: the right tail departs from e^-x^
:width: 100%
:align: center

Exercise 7. (a) The eigenvalue from one-sided shooting reaches the two-sided accuracy for $L\ge5$. (b) The wavefunction at the converged energy, $L=8$: the right tail departs from $e^{-x^2/2}$ at $x\approx6$ and grows exponentially.
```

**Answer and explanation** [11, ch. 3; 6]. Perhaps surprisingly, the **eigenvalue** converges to $E_0$ for all $5 \lesssim L \lesssim 20$ with the same accuracy ($3.9\times10^{-11}$) as the two-sided method. For $L<5$ the error is the box-truncation error (identical to the two-sided result of Problem 3); for $L \gtrsim 27$ the computation overflows. What happens is:

1. Beyond the right turning point the computed solution is $\psi = \alpha(E)\,\phi_{\downarrow} + \beta(E)\,\phi_{\uparrow}$, with $\phi_\uparrow \sim e^{+x^2/2}$. At $x=L$ the growing part dominates completely, so $\operatorname{sign}\psi_N = \operatorname{sign}\beta(E)$. $\beta(E)$ changes sign exactly at the discrete eigenvalue, and round-off adds to $\beta$ a contribution equivalent to an energy shift of order $\epsilon\approx10^{-16}$. Bisection on the *sign* is therefore insensitive to the instability: the eigenvalue survives.
2. The **wavefunction does not survive** (fault no. 4). Even at the converged energy, the residual $\beta$ (from the finite bisection resolution and round-off) is amplified by $e^{x^2/2}$. Panel (b) shows that for $L=8$ the computed $\psi$ follows the exact Gaussian only up to $x \approx 6$ and then grows to $|\psi(L)|\approx 0.07$ — a value $10^{12}$ times larger than the exact $\psi(8)\approx 10^{-14}$. Such a function cannot be normalised reliably, and expectation values ($\langle x^2\rangle$, the virial check) are wrong.
3. **Overflow.** The growing solution reaches $\sim10^{-10}e^{L^2}$ at $x=+L$; this exceeds the largest double ($1.8\times10^{308}$ [12]) when $L^2 \gtrsim 732$, i.e. $L\gtrsim 27$ (NaN at $L=30$).

So one-sided shooting gives correct energies for moderate $L$ but wrong wavefunctions and fails for large boxes; the two-sided method of Problem 3 avoids both problems by never integrating into a forbidden region.

**Program.** Exercise 7 is solved by its own self-contained program `ex07.py` (run it with `python3 ex07.py`, or press **Run** below).

```{runcode} python
:file: numerov/exercises/ex07.py
```

## References for this exercise

[6] P. Giannozzi, *Numerical Methods in Quantum Mechanics*, lecture notes, University of Udine (updated yearly).

[11] S. E. Koonin and D. C. Meredith, *Computational Physics: Fortran Version*, Addison-Wesley (1990), ch. 3.

[12] IEEE Std 754-2019, *IEEE Standard for Floating-Point Arithmetic*, IEEE (2019).
