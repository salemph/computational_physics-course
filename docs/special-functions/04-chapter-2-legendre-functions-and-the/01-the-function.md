# 2.1 The function

The **associated Legendre equation** [2, §14.2]

$$
(1-x^2)\,y'' - 2x\,y' + \left[l(l+1) - \frac{m^2}{1-x^2}\right]y = 0
$$

has, for integer $0\le m\le l$, the solution bounded on $[-1,1]$

$$
P_l^m(x) = (-1)^m(1-x^2)^{m/2}\frac{d^m}{dx^m}P_l(x),\qquad
P_l(x) = \frac{1}{2^l l!}\frac{d^l}{dx^l}(x^2-1)^l \;\;\text{(Rodrigues)}
$$

(the factor $(-1)^m$ is the Condon–Shortley phase, used by the DLMF [2, §14.7], mpmath [5] and SciPy [4]). Main properties [2, §14.7, §14.10, §14.17, §18.3, §18.9; 14, ch. 15; 10, ch. 7; 12, ch. 8]:

* Bonnet recurrence: $(l+1)P_{l+1} = (2l+1)xP_l - lP_{l-1}$, and $P_l'(x) = l\,[xP_l - P_{l-1}]/(x^2-1)$.
* Orthogonality: $\displaystyle\int_{-1}^{1}P_l^mP_{l'}^m\,dx = \frac{2}{2l+1}\frac{(l+m)!}{(l-m)!}\,\delta_{ll'}$.
* Explicit sum: $P_l(x) = 2^{-l}\sum_{k}(-1)^k\binom{l}{k}\binom{2l-2k}{l}x^{l-2k}$.
* Generating function: $(1-2xt+t^2)^{-1/2} = \sum_l P_l(x)t^l$.
* Spherical harmonics: $Y_{lm}(\theta,\phi) = \bar P_l^m(\cos\theta)\,e^{im\phi}/\sqrt{2\pi}$ with the orthonormal functions $\bar P_l^m = \sqrt{\tfrac{2l+1}{2}\tfrac{(l-m)!}{(l+m)!}}\,P_l^m$ [2, §14.30].

**Overflow-free normalised recurrence** (used in both codes) [18, ch. 4; 29, §6.8]: with $s = \sqrt{1-x^2}$,

$$
\bar P_0^0 = \tfrac{1}{\sqrt2},\quad
\bar P_m^m = -\sqrt{\tfrac{2m+1}{2m}}\,s\,\bar P_{m-1}^{m-1},\quad
\bar P_{m+1}^m = \sqrt{2m+3}\,x\,\bar P_m^m,\quad
\bar P_l^m = a_l\Big(x\bar P_{l-1}^m - \frac{\bar P_{l-2}^m}{a_{l-1}}\Big),\ a_l = \sqrt{\frac{4l^2-1}{l^2-m^2}} .
$$

No factorials appear, so arbitrarily large $l, m$ can be handled (the textbook form starts with $(2m-1)!!$, which overflows for $m\gtrsim150$).

```{figure} /special-functions/_img/python-ch2_functions.png
:alt: Legendre polynomials and orthonormal associated Legendre functions.
:width: 100%
:align: center

Legendre polynomials and orthonormal associated Legendre functions.
```
