# S4.3 — Finite spherical well (deuteron model)

For $l = 0$ and $E<0$: inside ($r<1$) $u = A\sin qr$, $q = \sqrt{2(V_0-|E|)}$; outside $u = Be^{-\kappa r}$, $\kappa = \sqrt{2|E|}$. Continuity of $u'/u$ at $r = 1$: $q\cot q = -\kappa$. A bound state needs $q_{\max} = \sqrt{2V_0} = 6.32$ to exceed $\pi/2$ (one state) or $3\pi/2 = 4.71$ (two); $5\pi/2 = 7.85$ is not reached: two bound states, $E = -16.3537992$ and $-5.9978397$. Numerov with the edge $r = 1$ on a node: with the naive value $V(1) = -V_0/2$ the error falls as $h^2$ ($5.9\times10^{-4}$ at $h = 0.01$); with the one-sided potential in the neighbouring stencils and the jump term $-\frac{h^3}{12}[k^2]u'$ at the edge (first course, Problem 2) it falls as $h^4$ ($2.7\times10^{-7}$ at $h = 0.01$, $1.1\times10^{-9}$ at $h = 0.0025$).

```{runcode} python
:file: special-functions/exercises/ch4_ex3.py
```
