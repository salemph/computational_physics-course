# 5.4 (d) Codes — Python 3 and Fortran 90

`iter_demo.py` and `iter_demo.f90` (Appendix C), modes `wielandt`, `gmres`, `autocorr`. The Fortran GMRES core:

```fortran
do j = 1, m
   call applyA(V(:,j), wv) ; sweeps = sweeps + 1          ! one transport sweep
   do i = 1, j                                            ! modified Gram-Schmidt
      H(i,j) = sum(wv*V(:,i)) ; wv = wv - H(i,j)*V(:,i)
   end do
   H(j+1,j) = sqrt(sum(wv*wv)) ; V(:,j+1) = wv/H(j+1,j)
   do i = 1, j - 1                                        ! previous Givens rotations
      tq = cs(i)*H(i,j) + sn(i)*H(i+1,j)
      H(i+1,j) = -sn(i)*H(i,j) + cs(i)*H(i+1,j) ; H(i,j) = tq
   end do
   den = hypot(H(j,j), H(j+1,j)) ; cs(j) = H(j,j)/den ; sn(j) = H(j+1,j)/den
   H(j,j) = den ; H(j+1,j) = 0.0_dp
   gv(j+1) = -sn(j)*gv(j) ; gv(j) = cs(j)*gv(j)           ! |gv(j+1)| = residual norm
   if (abs(gv(j+1)) < 1.0e-8_dp*bnorm) exit
end do
```

**Cross-check.** Python and Fortran give identical iteration counts and printed values (e.g. Wielandt 86/10 iterations at $a = 30$ cm, $k = 2.1816218179$; GMRES 414 sweeps, $\phi_{mid} = 875.926700$; $\tau_{int} = 10.24$ at $\delta = 1$).

## Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

```{runcode} python
:file: mc/code/iter/iter_demo.py
```

```{runcode} fortran
:file: mc/code/iter/iter_demo.f90
```
