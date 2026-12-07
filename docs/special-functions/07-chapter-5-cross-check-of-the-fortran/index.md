# Chapter 5 — Cross-check of the Fortran and Python implementations

The four Fortran 2008 programs implement exactly the same algorithms as the Python programs (same recurrences, same Frobenius series, same grids, same start index $j_s = \mathrm{nint}(r_s/h)$, same bisection counts). All tables in Chapters 1–4 are reproduced by the Fortran codes to every printed digit; the only differences are at the round-off level (last digit of numbers below $10^{-12}$). In addition, the Fortran versions use independent references that are unavailable in pure Python: the Fortran 2008 intrinsic `bessel_jn` [7; 8] (agreement with Miller's algorithm: $2.8\times10^{-16}$ for $n\le10$, $0.1\le x\le40$), and the exact value $|J_m(j_{m,1})|\le2\times10^{-16}$ at the computed zeros.

The Fortran programs write their convergence data to `ch1_f_conv.dat` … `ch4_f_conv.dat`; `plot_fortran_results.py` produces the following figure.

```{figure} /special-functions/_img/fortran-fortran_convergence.png
:alt: Convergence plots drawn from the Fortran output files. Left to right: hydrogen (naive vs Frobenius start), angular equation, circular well (start at first nodes vs at a fixed point
:width: 100%
:align: center

Convergence plots drawn from the Fortran output files. Left to right: hydrogen (naive vs Frobenius start), angular equation, circular well (start at first nodes vs at a fixed point), spherical well.
```

**Pitfalls met while writing the Fortran versions** (worth knowing for any Fortran work):

* Fortran is case-insensitive [8]: a variable `dP` silently shadows the kind parameter `dp`, and `N` and `n`, `Ex` and `ex` are the same name. All three occurred and were caught by the compiler.
* Array constructors cannot be indexed directly (`[1,2,3](i)` is illegal) — use a named array.
* The rounding of $r_s/h = 12.5$ differs between Python's `round` (to even: 12) and Fortran's `nint` (away from zero: 13); the Python codes use `int(x + 0.5)` to match.

## References for this chapter

[7] ISO/IEC 1539-1:2010, *Information technology — Programming languages — Fortran — Part 1: Base language* (Fortran 2008).

[8] M. Metcalf, J. Reid and M. Cohen, *Modern Fortran Explained: Incorporating Fortran 2018*, Oxford University Press (2018).
