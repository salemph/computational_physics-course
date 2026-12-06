# Appendix B — The Numerov Method for the Hydrogen Atom

**Scheme.** For $`u'' = f(r)u`$ with $`f = l(l + 1)/r^{2} - 2/r - 2E`$, Taylor expansion of $`u_{i \pm 1}`$ and elimination of $`u^{(4)}`$ through $`u^{(4)} = (fu)''`$ gives the Numerov recurrence, local error $`O\left( h^{6} \right)`$, global error $`O\left( h^{4} \right)`$ \[2, Ch. 8 context; standard\]:

$$
u_{i + 1}\left( 1 - \frac{h^{2}f_{i + 1}}{12} \right) = 2u_{i}\left( 1 + \frac{5h^{2}f_{i}}{12} \right) - u_{i - 1}\left( 1 - \frac{h^{2}f_{i - 1}}{12} \right).\quad\quad(B.1)
$$python

**Shooting.** Integrate outward from $`r = 0`$ for trial $`E`$; the $`n`$-th state with angular momentum $`l`$ has $`n - l - 1`$ interior nodes. Bisection on the node count brackets $`E_{n}`$; the number of sign changes of $`u`$ on $`\left\lbrack 0,R_{\max} \right\rbrack`$ jumps by one each time $`E`$ crosses an eigenvalue (Sturm oscillation theorem).

**The Coulomb singularity — a pitfall.** For $`l = 0`$, $`f(r) \sim - 2/r`$, so $`f_{0}`$ is infinite, but $`f(r)u(r) \rightarrow - 2`$ because $`u \sim r`$. A naive start ($`u_{0} = 0`$, $`u_{1} = h`$, drop the $`f_{0}u_{0}`$ term) commits an $`O\left( h^{2} \right)`$ error in the first step that pollutes the whole solution. The correct start uses the series $`u = r^{l + 1}\left( 1 - r/(l + 1) + \ldots \right)`$ and keeps the finite limit of $`f_{0}u_{0}`$:

    u1 = h**(l + 1) * (1.0 - h / (l + 1))     # series start
    g0 = -2.0 if l == 0 else 0.0               # lim_{r->0} f(r) u(r)
    u2 = (2*u1*(1 + 5*h*h*f1/12) + h*h*g0/12) / (1 - h*h*f2/12)

**Verification and observed order.** $`E_{1}`$ for $`R_{\max} = 60`$:

| 
$$
h
$$ | **0.08** | **0.04** | **0.02** | **0.01** | **0.005** |
|----|----|----|----|----|----|
| naive start: error | 
$$
2.0 \times 10^{- 3}
$$ | 
$$
5.1 \times 10^{- 4}
$$ | 
$$
1.3 \times 10^{- 4}
$$ | 
$$
3.3 \times 10^{- 5}
$$ | 
$$
8.3 \times 10^{- 6}
$$ |
| series start: error | 
$$
7.2 \times 10^{- 6}
$$ | 
$$
4.5 \times 10^{- 7}
$$ | 
$$
2.8 \times 10^{- 8}
$$ | 
$$
1.8 \times 10^{- 9}
$$ | 
$$
1.1 \times 10^{- 10}
$$ |

Observed orders: **1.97** (naive) and **3.997** (series) against the theoretical 4. The Python and Fortran codes (numerov_h.py, numerov_h.f90) give identical eigenvalues to 10 digits; at $`h = 0.01`$ the series start is 20 000 times more accurate than the naive start at the same cost.

<figure>
<img src="docs/monte-carlo-deterministic-methods/media/media/image40.png" style="width:3.61667in;height:2.46241in" alt="Numerov for hydrogen: the singular start degrades a fourth-order method to second order." />
<figcaption aria-hidden="true"><p>Numerov for hydrogen: the singular start degrades a fourth-order method to second order.</p></figcaption>
</figure>
