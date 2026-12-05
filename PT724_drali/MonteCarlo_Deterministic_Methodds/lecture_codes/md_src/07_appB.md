# Appendix B — The Numerov Method for the Hydrogen Atom

**Scheme.** For $u''=f(r)u$ with $f=l(l+1)/r^2-2/r-2E$, Taylor expansion of $u_{i\pm1}$ and elimination of $u^{(4)}$ through $u^{(4)}=(fu)''$ gives the Numerov recurrence, local error $O(h^6)$, global error $O(h^4)$ [2, Ch. 8 context; standard]:

$$u_{i+1}\Big(1-\frac{h^2f_{i+1}}{12}\Big)=2u_i\Big(1+\frac{5h^2f_i}{12}\Big)-u_{i-1}\Big(1-\frac{h^2f_{i-1}}{12}\Big).\qquad(\mathrm{B}.1)$$

**Shooting.** Integrate outward from $r=0$ for trial $E$; the $n$-th state with angular momentum $l$ has $n-l-1$ interior nodes. Bisection on the node count brackets $E_n$; the number of sign changes of $u$ on $[0,R_{\max}]$ jumps by one each time $E$ crosses an eigenvalue (Sturm oscillation theorem).

**The Coulomb singularity — a pitfall.** For $l=0$, $f(r)\sim-2/r$, so $f_0$ is infinite, but $f(r)u(r)\to-2$ because $u\sim r$. A naive start ($u_0=0$, $u_1=h$, drop the $f_0u_0$ term) commits an $O(h^2)$ error in the first step that pollutes the whole solution. The correct start uses the series $u=r^{l+1}(1-r/(l+1)+\dots)$ and keeps the finite limit of $f_0u_0$:

```python
u1 = h**(l + 1) * (1.0 - h / (l + 1))     # series start
g0 = -2.0 if l == 0 else 0.0               # lim_{r->0} f(r) u(r)
u2 = (2*u1*(1 + 5*h*h*f1/12) + h*h*g0/12) / (1 - h*h*f2/12)
```

**Verification and observed order.** $E_1$ for $R_{\max}=60$:

| $h$ | 0.08 | 0.04 | 0.02 | 0.01 | 0.005 |
|---|---|---|---|---|---|
| naive start: error | $2.0\times10^{-3}$ | $5.1\times10^{-4}$ | $1.3\times10^{-4}$ | $3.3\times10^{-5}$ | $8.3\times10^{-6}$ |
| series start: error | $7.2\times10^{-6}$ | $4.5\times10^{-7}$ | $2.8\times10^{-8}$ | $1.8\times10^{-9}$ | $1.1\times10^{-10}$ |

Observed orders: **1.97** (naive) and **3.997** (series) against the theoretical 4. The Python and Fortran codes (numerov_h.py, numerov_h.f90) give identical eigenvalues to 10 digits; at $h=0.01$ the series start is 20 000 times more accurate than the naive start at the same cost.

![Numerov for hydrogen: the singular start degrades a fourth-order method to second order.](/home/claude/lec/figs/h_numerov.png){width=62%}

\newpage
