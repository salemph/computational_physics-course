# Part V — Cross-check of the Fortran and Python implementations

All three Fortran programs reproduce the Python tables digit for digit (the only differences are in the last digit of quantities at the round-off level, e.g. $1.2\times10^{-12}$ vs $1.5\times10^{-12}$). The Fortran programs write their data to `.dat` files; `plot_fortran_results.py` draws the following figure from them.

```{figure} /numerov/_img/fortran-fortran_convergence.png
:alt: Convergence plots produced from the Fortran output files. Left: Problem 1; centre: Problem 2 (three treatments of the discontinuity); right: Problem 3.
:width: 100%
:align: center

Convergence plots produced from the Fortran output files. Left: Problem 1; centre: Problem 2 (three treatments of the discontinuity); right: Problem 3.
```
