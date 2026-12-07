# The Numerov Method for the One-Dimensional Schrödinger Equation

*Course notes — free particle, square potential barrier and harmonic oscillator, with normalisation, error analysis, convergence studies, and Python 3 / Fortran 90 codes*

Each problem is treated in the same order: physics and exact solution, numerical scheme, logic chart, Python 3 and Fortran 90 codes, results and verification, error analysis.

```{admonition} Running the programs on these pages
:class: tip
Every program listing has a **▶ Run** button. **Python** runs inside your browser (Pyodide/WebAssembly with NumPy, SciPy, Matplotlib and mpmath — the first run downloads the interpreter, about 30 MB, and is cached afterwards). **Fortran** is compiled with gfortran and run on the public [Compiler Explorer](https://godbolt.org) service. Press **Edit** to change the code or the **arguments** field to change the parameters; **Download** gives the original file. The recorded output of the repository version is shown under each program for comparison.
```

```{toctree}
:caption: Course notes
:maxdepth: 2
:titlesonly:

notes-01-how-to-use-these-notes/index
notes-02-part-i-the-numerov-method/index
notes-03-part-ii-problem-1-the-free-particle/index
notes-04-part-iii-problem-2-the-square-potential/index
notes-05-part-iv-problem-3-the-quantum-harmonic/index
notes-06-part-v-cross-check-of-the-fortran-and/index
notes-07-part-vi-summary/index
notes-08-part-vii-exercises/index
notes-09-references/index
```

```{toctree}
:caption: Worked solutions of the exercises
:maxdepth: 2
:titlesonly:

solutions-01-how-the-solutions-are-organised/index
solutions-02-exercise-1-order-from-two-grids/index
solutions-03-exercise-2-a-better-start/index
solutions-04-exercise-3-points-per-wavelength/index
solutions-05-exercise-4-dispersion-relation-in-the/index
solutions-06-exercise-5-thick-barrier/index
solutions-07-exercise-6-smooth-barrier/index
solutions-08-exercise-7-one-sided-shooting/index
solutions-09-exercise-8-anharmonic-oscillator/index
solutions-10-exercise-9-finite-square-well/index
solutions-11-exercise-10-round-off-in-single/index
solutions-12-references/index
solutions-13-appendix-codes/index
```

```{toctree}
:caption: Interactive lessons
:maxdepth: 1

lesson-numerov-method
```
