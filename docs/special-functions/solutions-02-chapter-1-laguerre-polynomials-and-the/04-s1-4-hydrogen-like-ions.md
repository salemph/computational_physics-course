# S1.4 — Hydrogen-like ions

With $V = -Z/r$ the radial equation is $u'' = [l(l+1)/r^2 - 2Z/r - 2E]u$. Substituting $r = \rho/Z$ gives $Z^2\{u_{\rho\rho} - [l(l+1)/\rho^2 - 2/\rho - 2E/Z^2]u\} = 0$: the hydrogen equation with energy $E/Z^2$. Hence $E_n = -Z^2/(2n^2)$ and every length scales as $1/Z$. In the code, $2/r\to 2Z/r$ in $k^2$, $a_1 = -2Z/(2l+2)$ and $k(k+2l+1)a_k = -2Za_{k-1} - 2Ea_{k-2}$ in the Frobenius series, and $2/n\to 2Z/n$ in $R_{nl}$. Because the box, the step and the start radius can all be taken $Z$ times smaller, the same number of grid points gives the same relative accuracy. For He$^+$ ($Z = 2$, $h = 0.005$, $R = 20n$): $E_1 = -2.00000000037$, and $|\Delta E| \le 6\times10^{-12}$ for $n = 2, 3$ and all $l$.

```{runcode} python
:file: special-functions/exercises/ch1_ex4.py
```
