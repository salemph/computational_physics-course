# S2.4 — Rotor in an electric field

(a) In the basis $\bar P_l^0$ the operator $\cos\theta$ couples only $l \leftrightarrow l\pm1$, with $\langle l|\cos\theta|l+1\rangle = (l+1)/\sqrt{(2l+1)(2l+3)}$. First order vanishes by parity; second order: $\lambda_0^{(2)} = -\beta^2|\langle0|\cos\theta|1\rangle|^2/(2-0) = -\beta^2(1/3)/2 = -\beta^2/6$. (b) Diagonalising $H = l(l+1)\delta_{ll'} + \beta\langle l|\cos\theta|l'\rangle$ for $l < 40$: $\lambda_0 = -0.0016656495$ ($\beta = 0.1$; perturbation theory $-0.0016667$) and $\lambda_0 = -0.1576634831$ ($\beta = 1$; perturbation theory $-0.1667$). (c) Numerov from both poles with the Frobenius series of $u'' + [\lambda + \frac14 + \frac{1}{4\sin^2\theta} - \beta\cos\theta]u = 0$: with $u = \theta^{1/2}\sum a_k\theta^{2k}$, $1/\sin^2\theta = \sum b_j\theta^{2j-2}$, $\cos\theta = \sum g_j\theta^{2j}$, $g_j = (-1)^j/(2j)!$:
$$4k^2a_k = -(\lambda+\tfrac14)a_{k-1} - \tfrac14\sum_{j\ge1}b_ja_{k-j} + \beta\sum_{j\ge0}g_ja_{k-1-j}.$$
At the second pole $\cos\theta = -\cos(\pi-\theta)$, so the same series is used with $\beta\to-\beta$. Result: $-0.0016656497$ and $-0.1576634833$ at $N = 800$, agreeing with (b). **The trap:** a series without the $\cos$ term gives $\approx -0.00104$ and $\approx -0.0997$ — about 40 % wrong — and refining $h$ does not reveal it.

```{runcode} python
:file: special-functions/exercises/ch2_ex4.py
```
