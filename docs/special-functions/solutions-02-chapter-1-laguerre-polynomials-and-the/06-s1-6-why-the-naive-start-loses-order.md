# S1.6 — Why the naive start loses order

The Numerov stencil at $n = 1$ needs $c_0u_0 = \lim_{r\to0}(u + \tfrac{h^2}{12}k^2u) = \tfrac{h^2}{12}\lim k^2u$. With $u = r^{l+1}(1 - r/(l+1) + \dots)$: for $l = 0$, $k^2u \approx (2Z/r)\,r \to 2Z$; for $l = 1$, $u = ar^2+\dots$ and $k^2u \approx -\frac{2}{r^2}ar^2 \to -2a$; for $l \ge 2$ the limit is 0. The naive start uses 0 instead. The missing term is $\tfrac{h^2}{12}\cdot 2Z$ against $u_1 \approx h$ for $l = 0$ — a relative defect $\delta = O(h)$ — and $\tfrac{h^2}{12}\cdot 2a$ against $u_1 \approx ah^2$ for $l = 1$ — $\delta = O(1)$. By Part 0 the defect excites the irregular solution with amplitude $\delta\,h^{s_{reg}-s_{irr}} = \delta\,h^{2l+1}$, so the eigenvalue error is $O(h\cdot h) = O(h^2)$ for s states and $O(1\cdot h^3) = O(h^3)$ for p states. Measured orders: 1.98 (1s) and 3.00 (2p) with the naive start, 4.0 for all states with the Frobenius start; for 3d both starts agree (the limit vanishes).

```{runcode} python
:file: special-functions/exercises/ch1_ex6.py
```
