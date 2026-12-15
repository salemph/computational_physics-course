# Monte Carlo and Deterministic Methods

*Neutron transport and the hydrogen atom — theory, Python 3 and Fortran 90 codes, verification, convergence and production codes*

Each chapter follows the same plan: (a) theory, (b) analytical scheme, (c) numerical scheme, (d) codes, (e) verification, (f) error and convergence, (g) known faults, (h) exercises with worked solutions in Appendix A.

```{admonition} Running the programs on these pages
:class: tip
Every program listing has a **▶ Run** button. **Python** runs inside your browser (Pyodide/WebAssembly with NumPy, SciPy, Matplotlib and mpmath — the first run downloads the interpreter, about 30 MB, and is cached afterwards). **Fortran** is compiled with gfortran and run on the public [Compiler Explorer](https://godbolt.org) service. Press **Edit** to change the code or the **arguments** field to change the parameters; **Download** gives the original file. The recorded output of the repository version is shown under each program for comparison.
```

```{toctree}
:caption: Lecture notes
:maxdepth: 2
:titlesonly:

notes-01-how-to-use-these-notes/index
notes-02-part-0-foundations-in-brief/index
notes-03-chapter-1-monte-carlo-methods/index
notes-04-chapter-2-deterministic-methods-and/index
notes-05-chapter-3-recurrence-relations-in-both/index
notes-06-chapter-4-resonance-absorption-and-self/index
notes-07-chapter-5-recursive-and-iterative/index
notes-08-chapter-6-convergence-theory-for-both/index
notes-09-chapter-7-production-codes-two-classic/index
notes-10-chapter-8-deterministic-versus-monte/index
notes-11-appendix-a-worked-solutions-to-the/index
notes-12-appendix-b-the-numerov-method-for-the/index
notes-13-appendix-c-program-listings/index
notes-14-bibliography/index
```

```{toctree}
:caption: Exercise set with full solutions
:maxdepth: 2
:titlesonly:

exercise-set-01-about-this-exercise-set/index
exercise-set-02-exercises/index
exercise-set-03-full-solutions/index
exercise-set-04-four-short-programs-to-remember/index
```

```{toctree}
:caption: Case study 1: Am–Be source in a lead capsule (Geant4)
:maxdepth: 2
:titlesonly:

ambe-case-study-01-the-am-be-problem/index
ambe-case-study-02-why-the-he-3-tubes-recorded-no-energy/index
ambe-case-study-03-errors-found-in-the-code-and-the-fixes/index
ambe-case-study-04-before-using-the-results/index
```

```{toctree}
:caption: Case study 2: Jezebel with a detector (SCALE and Geant4)
:maxdepth: 2
:titlesonly:

jezebel-case-study-01-the-jezebel-problem/index
jezebel-case-study-02-the-scale-input/index
jezebel-case-study-03-the-same-problem-in-geant4/index
jezebel-case-study-04-jezebel-exercises/index
```
