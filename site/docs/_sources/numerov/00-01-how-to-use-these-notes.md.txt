# How to use these notes

These notes form a self-contained study unit on one of the most useful algorithms of computational quantum mechanics. Each of the three physical problems is treated in exactly the same order, so that the student can see how the same tool is adapted to different physics:

1.  **Physics and analytical solution** — the exact result we will test against.
2.  **Numerical scheme** — the discretised equations, boundary conditions and the algorithmic strategy (shooting, matching, scattering).
3.  **Logic chart** — a flowchart of the program.
4.  **Codes** — complete Python 3 and Fortran 90 programs. Both versions implement the same algorithm and give the same numbers to all printed digits.
5.  **Results, normalisation and verification.**
6.  **Error analysis and convergence plots.**

Units used throughout: $`\hslash = m = 1`$ (and $`\omega = 1`$ for the oscillator). The time-independent Schrödinger equation then reads

$$
- \frac{1}{2}\,\psi''(x) + V(x)\,\psi(x) = E\,\psi(x)\quad \Leftrightarrow \quad\psi''(x) = - k^{2}(x)\,\psi(x),\quad\quad k^{2}(x) = 2\,\left\lbrack E - V(x) \right\rbrack.
$$

In regions where $`E > V`$ (classically allowed) $`k^{2} > 0`$ and $`\psi`$ oscillates; where $`E < V`$ (classically forbidden) $`k^{2} < 0`$ and $`\psi`$ grows or decays exponentially. This sign change is the source of most of the practical difficulties discussed below.

<figure>
<img src="docs/numerov/media/media/image1.png" style="width:5.83333in;height:1.48485in" alt="The three model potentials studied in this unit." />
<figcaption aria-hidden="true"><p>The three model potentials studied in this unit.</p></figcaption>
</figure>

**Software.** Python 3 with NumPy and Matplotlib; any Fortran 90 compiler (e.g. `gfortran`). Compile and run each Fortran program with

    gfortran -O2 -o p1 p1_free_particle.f90 && ./p1
    gfortran -O2 -o p2 p2_square_barrier.f90 && ./p2
    gfortran -O2 -o p3 p3_harmonic_oscillator.f90 && ./p3
    python3 plot_fortran_results.py      # plots the .dat files written by the Fortran codes

and each Python program with `python3 p1_free_particle.py` etc.
