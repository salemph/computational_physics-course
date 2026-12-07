# How to use these notes

These notes form a self-contained study unit on one of the most useful algorithms of computational quantum mechanics [1; 2; 3; 4]. Each of the three physical problems is treated in exactly the same order, so that the student can see how the same tool is adapted to different physics:

1. **Physics and analytical solution** — the exact result we will test against.
2. **Numerical scheme** — the discretised equations, boundary conditions and the algorithmic strategy (shooting, matching, scattering).
3. **Logic chart** — a flowchart of the program.
4. **Codes** — complete Python 3 and Fortran 90 programs. Both versions implement the same algorithm and give the same numbers to all printed digits.
5. **Results, normalisation and verification.**
6. **Error analysis and convergence plots.**

Units used throughout: $\hbar = m = 1$ (and $\omega = 1$ for the oscillator). The time-independent Schrödinger equation [5, ch. 2; 6] then reads

$$
-\frac{1}{2}\,\psi''(x) + V(x)\,\psi(x) = E\,\psi(x)
\quad\Longleftrightarrow\quad
\psi''(x) = -k^2(x)\,\psi(x),\qquad k^2(x) = 2\,[E - V(x)] .
$$

In regions where $E > V$ (classically allowed) $k^2 > 0$ and $\psi$ oscillates; where $E < V$ (classically forbidden) $k^2 < 0$ and $\psi$ grows or decays exponentially. This sign change is the source of most of the practical difficulties discussed below.

```{figure} /numerov/_img/figures-fig_potentials.png
:alt: The three model potentials studied in this unit.
:width: 100%
:align: center

The three model potentials studied in this unit.
```

**Software.** Python 3 with NumPy [7] and Matplotlib; any Fortran 90 compiler (e.g. `gfortran`) [8]. Compile and run each Fortran program with

```bash
gfortran -O2 -o p1 p1_free_particle.f90 && ./p1
gfortran -O2 -o p2 p2_square_barrier.f90 && ./p2
gfortran -O2 -o p3 p3_harmonic_oscillator.f90 && ./p3
python3 plot_fortran_results.py      # plots the .dat files written by the Fortran codes
```

and each Python program with `python3 p1_free_particle.py` etc.

## References for this chapter

[1] B. V. Numerov, "A method of extrapolation of perturbations", *Monthly Notices of the Royal Astronomical Society* **84**, 592–601 (1924).

[2] J. M. Blatt, "Practical points concerning the solution of the Schrödinger equation", *Journal of Computational Physics* **1**, 382–396 (1967).

[3] S. E. Koonin and D. C. Meredith, *Computational Physics: Fortran Version*, Addison-Wesley (1990), ch. 3.

[4] J. M. Thijssen, *Computational Physics*, 2nd ed., Cambridge University Press (2007).

[5] D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press (2018).

[6] J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 2nd ed., Cambridge University Press (2017).

[7] C. R. Harris et al., "Array programming with NumPy", *Nature* **585**, 357–362 (2020).

[8] M. Metcalf, J. Reid and M. Cohen, *Modern Fortran Explained: Incorporating Fortran 2018*, Oxford University Press (2018).
