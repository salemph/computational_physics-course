# 3.4 (d) Codes — Python 3 and Fortran 90

`rec_demo.py` and `rec_demo.f90` (Appendix C) implement the four modes `legendre`, `expint`, `skip`, `neumann`. The Fortran version shares `rng_mod.f90` with Chapter 1. The skip-ahead kernel:

```fortran
function skip_ahead(x0, kin) result(xk)        ! x_{n+k} = g^k x_n mod 2^48
  integer(i8), intent(in) :: x0, kin
  integer(i8) :: xk, gk, base, kq
  gk = 1_i8 ; base = G ; kq = kin
  do while (kq > 0)
     if (mod(kq, 2_i8) == 1) gk = mulmod48(gk, base)
     base = mulmod48(base, base) ; kq = kq/2
  end do
  xk = mulmod48(gk, x0)
end function skip_ahead
```

**Cross-check.** For every mode the two languages print identical digits: e.g. the 200 000-history Neumann table, the $E_{n}$ tables, and the skip-ahead result $x_{1000} = 78\, 021\, 279\, 959\, 517$ and $x_{10^{12}} = 28\, 772\, 838\, 068\, 541$.

## Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

```{runcode} python
:file: mc/code/rec/rec_demo.py
```

```{runcode} fortran
:file: mc/code/rec/rec_demo.f90
```
