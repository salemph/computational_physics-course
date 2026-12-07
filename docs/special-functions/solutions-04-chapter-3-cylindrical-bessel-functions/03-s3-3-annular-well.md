# S3.3 — Annular well

For $a < r < 1$ the general solution is $R = AJ_0(kr) + BY_0(kr)$ ($Y_0$ is allowed because $r = 0$ is excluded). $R(a) = 0$ gives $R \propto J_0(kr)Y_0(ka) - J_0(ka)Y_0(kr)$, and $R(1) = 0$ gives $J_0(ka)Y_0(k) - J_0(k)Y_0(ka) = 0$. For a thin annulus $k$ is large, $J_0(z) \approx \sqrt{2/\pi z}\cos(z-\pi/4)$, $Y_0(z) \approx \sqrt{2/\pi z}\sin(z-\pi/4)$, and the condition becomes $\sin(k(1-a)) = 0$: $k_1 \approx \pi/(1-a) = 6.283$. Exact: $k_1 = 6.246061839$, $E_1 = k_1^2/2 = 19.5066442$. Numerov for $u = \sqrt r R$ ($u'' + [2E + 1/(4r^2)]u = 0$, $u_0 = 0$, $u_1$ arbitrary) converges with order 4 — $|\Delta E| = 2.0\times10^{-5}, 1.3\times10^{-6}, 7.9\times10^{-8}$ for $N = 25, 50, 100$ — without any special start, because the singular point is outside the domain.

```{runcode} python
:file: special-functions/exercises/ch3_ex3.py
```
