# S3.4 — Fault theory for $m = 1$

For $u = \sqrt rR$ the indicial exponents are $s = \frac12\pm m$: $r^{3/2}$ (regular) and $r^{-1/2}$ (irregular) for $m = 1$. Their ratio at $r = h$ is $h^{2}$. Starting at the first nodes, the stencil defect is $O(1)$ (the solution is not smooth there), so the irregular solution is excited with amplitude $\sim h^2$ and the eigenvalue error is $O(h^2)$. Measured orders 1.94, 1.98, 2.00, 2.00; with the Frobenius start at $r_s = 1/8$ the order is 4 (the $N = 20$ entry, $4.4\times10^{-7}$, is accidentally small).

```{runcode} python
:file: special-functions/exercises/ch3_ex4.py
```
