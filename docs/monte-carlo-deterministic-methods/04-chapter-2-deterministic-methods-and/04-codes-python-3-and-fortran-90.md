# 2.4 (d) Codes — Python 3 and Fortran 90

| **Program**                                                               | **Python**     | **Fortran 90**  | **Cross-check**                                                                                   |
|------------------|------------------|------------------|------------------|
| $S_{N}$ slab: `keff`, `beam`, `fixed` (SI/DSA) modes; GL and double-Gauss | sn_slab.py     | sn_slab.f90     | all printed digits equal ($k$ to 8 decimals, flux ratios to 7 digits, identical iteration counts) |
| Diffusion slab/sphere                                                     | diff1d.py      | diff1d.f90      | $k$ equal to 8 digits for all four benchmarks                                                     |
| Hydrogen FD                                                               | fd_hydrogen.py | fd_hydrogen.f90 | eigenvalues and norms equal to 8–10 digits; orthogonality $< 10^{- 13}$ in both                   |
| Numerov (Appendix B)                                                      | numerov_h.py   | numerov_h.f90   | eigenvalues equal to 10 digits                                                                    |
| Collision probability                                                     | cp_slab.py     | —               | against $S_{N}$ and the exact $k$                                                                 |

**The sweep kernel** (Fortran; the Python is identical):

```fortran
do m = N/2 + 1, N                     ! mu > 0, left -> right
   am = mu(m) ; c2 = 2.0_dp*am/dx
   pin = 0.0_dp
   if (reflect) pin = psl(N + 1 - m)  ! reflective BC at x = 0
   do i = 1, nx
      pc   = (q(i) + c2*pin)/(sig_t + c2)      ! Eq. (2.8)
      pout = 2.0_dp*pc - pin                   ! diamond closure
      phi(i) = phi(i) + w(m)*pc
      pin = pout
   end do
end do
```

**Gauss–Legendre nodes** (Python): Newton iteration on $P_{N}$ with the recurrence (2.2), checked against `numpy.polynomial.legendre.leggauss` to $10^{- 16}$:

```python
for n in range(2, N + 1):
    p0, p1 = p1, ((2*n - 1)*x*p1 - (n - 1)*p0) / n     # DLMF 18.9.1
dp = N * (x*p1 - p0) / (x*x - 1.0)
x -= p1 / dp
w = 2.0 / ((1.0 - x*x) * dp * dp)
```

A practical lesson from writing the Fortran versions: Fortran is case-insensitive, so `N` (quadrature order) and `n` (loop index), `B` (buckling) and `b` (matrix diagonal), `E` and `e` all clash — the compiler reported each conflict, and the variables were renamed.

## Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

```{runcode} python
:file: mc/code/det/sn_slab.py
```

```{runcode} fortran
:file: mc/code/det/sn_slab.f90
```

```{runcode} python
:file: mc/code/det/diff1d.py
```

```{runcode} fortran
:file: mc/code/det/diff1d.f90
```

```{runcode} python
:file: mc/code/det/cp_slab.py
```

```{runcode} python
:file: mc/code/det/fd_hydrogen.py
```

```{runcode} fortran
:file: mc/code/det/fd_hydrogen.f90
```
