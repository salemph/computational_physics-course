# S2.5 — The $m = 0$ fault

Near $\theta = 0$, $u'' + \frac{1/4-m^2}{\theta^2}u \approx 0$; with $u = \theta^s$ the indicial equation $s(s-1) + \frac14 - m^2 = 0$ gives $s = \frac12\pm m$. For $m = 0$ the root is double, so the second solution is $\theta^{1/2}\ln\theta$. A start at the first grid nodes makes an $h$-independent relative defect $\delta$ (Part 0); the irregular solution is excited with amplitude $\sim\delta\,u_{reg}(h)/u_{irr}(h) = \delta/|\ln h|$, which decreases only logarithmically — in practice not at all. The table ($l = 2$) shows $|\Delta\lambda| = 1.44, 1.63, 1.70, 1.72, 1.73, 1.73\times10^{-2}$ for $N = 20 \dots 640$: converged in $h$ and wrong in the second digit. For $m = 1$ the ratio is $h^{2}$ and the order is 2; the Frobenius start at fixed $\theta_s = 0.4$ gives order 4 for every $m$.

```{runcode} python
:file: special-functions/exercises/ch2_ex5.py
```
