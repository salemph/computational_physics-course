# Numerical scheme

* Grid: $x_j = j h$, $h = L/N$, $j = 0,\dots,N$; $k^2_j = 2E$ (constant).
* **Part A.** Starting values $\psi_0 = 0$ and either the exact $\psi_1 = \sin kh$ or the Taylor approximation $\psi_1 = kh$ (error $k^3h^3/6$). Integrate forward to $X = 10$ and record $\max_j|\psi_j - \sin kx_j|$ for $N = 25 \ldots 3200$.
* **Part B.** For a trial $E$: $\psi_0 = 0$, $\psi_1 = \eta$ (any small number — the scale is irrelevant), integrate to $x_N = L$. The eigenvalue condition is
$$F(E) \equiv \psi_N(E) = 0 .$$
Scan $E$ to find a sign change of $F$, refine by bisection to relative tolerance $10^{-13}$, integrate once more at the converged $E$, normalise with Simpson, fix the arbitrary sign, and compare with the exact $\psi_n$.
