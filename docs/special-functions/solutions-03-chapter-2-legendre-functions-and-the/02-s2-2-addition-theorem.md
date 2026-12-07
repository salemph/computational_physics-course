# S2.2 — Addition theorem

The addition theorem $P_l(\cos\gamma) = \frac{4\pi}{2l+1}\sum_{m=-l}^{l}Y_{lm}^*(\theta',\phi')Y_{lm}(\theta,\phi)$ with the two directions equal ($\gamma = 0$, $P_l(1) = 1$) gives $\sum_m|Y_{lm}(\theta,\phi)|^2 = (2l+1)/4\pi$: the total probability density of an $l$-shell is isotropic (Unsöld's theorem). With $Y_{lm} = \bar P_l^{|m|}(\cos\theta)e^{im\phi}/\sqrt{2\pi}$ from the normalised recurrence: $l = 5$, $\theta = 0.7$: $0.8753521870054249$ against $11/4\pi = 0.8753521870054244$; the identity also holds to $2\times10^{-14}$ for $l = 150$, where the unnormalised recurrence would overflow.

```{runcode} python
:file: special-functions/exercises/ch2_ex2.py
```
