# Chapter 5 — Cross-check of the Fortran and Python implementations

The four Fortran 2008 programs implement exactly the same algorithms as the Python programs (same recurrences, same Frobenius series, same grids, same start index $`j_{s} = nint\left( r_{s}/h \right)`$, same bisection counts). All tables in Chapters 1–4 are reproduced by the Fortran codes to every printed digit; the only differences are at the round-off level (last digit of numbers below $`10^{- 12}`$). In addition, the Fortran versions use independent references that are unavailable in pure Python: the Fortran 2008 intrinsic `bessel_jn` (agreement with Miller’s algorithm: $`2.8 \times 10^{- 16}`$ for $`n \leq 10`$, $`0.1 \leq x \leq 40`$), and the exact value $`\left| J_{m}\left( j_{m,1} \right) \right| \leq 2 \times 10^{- 16}`$ at the computed zeros.

The Fortran programs write their convergence data to `ch1_f_conv.dat` … `ch4_f_conv.dat`; `plot_fortran_results.py` produces the following figure.

<figure>
<img src="docs/special-functions/media/media/image25.png" style="width:5.83333in;height:1.42187in" alt="Convergence plots drawn from the Fortran output files. Left to right: hydrogen (naive vs Frobenius start), angular equation, circular well (start at first nodes vs at a fixed point), spherical well." />
<figcaption aria-hidden="true"><p>Convergence plots drawn from the Fortran output files. Left to right: hydrogen (naive vs Frobenius start), angular equation, circular well (start at first nodes vs at a fixed point), spherical well.</p></figcaption>
</figure>

**Pitfalls met while writing the Fortran versions** (worth knowing for any Fortran work):

- Fortran is case-insensitive: a variable `dP` silently shadows the kind parameter `dp`, and `N` and `n`, `Ex` and `ex` are the same name. All three occurred and were caught by the compiler.
- Array constructors cannot be indexed directly (`[1,2,3](i)` is illegal) — use a named array.
- The rounding of $`r_{s}/h = 12.5`$ differs between Python’s `round` (to even: 12) and Fortran’s `nint` (away from zero: 13); the Python codes use `int(x + 0.5)` to match.
