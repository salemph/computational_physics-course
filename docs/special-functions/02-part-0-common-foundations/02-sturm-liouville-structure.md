# Sturm–Liouville structure

All four ordinary differential equations are of Sturm–Liouville form

$$
-\big(p(x)\,y'\big)' + q(x)\,y = \lambda\,w(x)\,y ,
$$

with a positive weight $w$. On an interval with suitable boundary conditions the eigenfunctions are **orthogonal** with weight $w$, the eigenvalues are real and simple, and the $n$-th eigenfunction has $n$ nodes (Sturm oscillation theorem) [13, ch. V–VI; 14, ch. 8]. Orthogonality is therefore a built-in verification tool for every numerical solution in this course.

| Family | $p(x)$ | $w(x)$ | interval | singular points |
|---|---|---|---|---|
| Laguerre $L_n^{(\alpha)}$ | $x^{\alpha+1}e^{-x}$ | $x^\alpha e^{-x}$ | $[0,\infty)$ | regular at 0, irregular at $\infty$ |
| Legendre $P_l^m$ | $1-x^2$ | 1 | $[-1,1]$ | regular at $\pm1$ |
| Bessel $J_m(kr)$ | $r$ | $r$ | $[0,a]$ | regular at 0 |
| spherical Bessel $j_l(kr)$ | $r^2$ | $r^2$ | $[0,a]$ | regular at 0 |
