# Four short programs to remember

Each program fits on one screen and follows a four-word hook. The Python and Fortran versions do the same steps in the same order. The full course codes (Chapters 1 and 2, Appendix C) add the portable generator, tallies, DSA, other geometries and the remaining studies.

| **Program**                                  | **Hook**                       | **Python**                | **Fortran**               | **Exact**          |
|---------------|---------------|---------------|---------------|---------------|
| `mc_k` — Monte Carlo $k$, Ua slab            | FLY – HIT – CHOOSE – SCORE     | 1.00332 ± 0.00171         | 0.99780 ± 0.00169         | 1                  |
| `vmc_h` — VMC hydrogen, $\alpha = 0.8,1,1.2$ | STEP – TEST – ACCEPT – AVERAGE | −0.4802, −0.5000, −0.4821 | −0.4765, −0.5000, −0.4808 | −0.48, −0.5, −0.48 |
| `sn_k` — $S_{16}$ double-Gauss, 200 cells    | SOURCE – SWEEP – SUM – UPDATE  | 0.9999993                 | 0.9999993                 | 1                  |
| `fd_h` — FD hydrogen, $h = 0.03$             | GRID – MATRIX – SOLVE – CHECK  | −0.499888, −0.124993      | −0.499888, −0.124993      | −0.5, −0.125       |

The Monte Carlo results differ between the languages because each uses its own built-in random generator; both lie within 2σ of the exact value (VMC errors ≈ 0.002). The deterministic results agree to every digit. Run: `python3 mc_k.py`, or `gfortran -O2 mc_k.f90 -o mc_k && ./mc_k`.

```{toctree}
:maxdepth: 1
:titlesonly:

01-mc-k-monte-carlo-k-of-a-bare-ua-slab
02-vmc-h-variational-monte-carlo-for
03-sn-k-s16-double-gauss-k-eigenvalue
04-fd-h-hydrogen-by-finite-differences
```
