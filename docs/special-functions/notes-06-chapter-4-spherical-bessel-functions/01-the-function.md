# 4.1 The function

The spherical Bessel functions solve [2, §10.47]

$$
x^2y'' + 2x\,y' + [x^2 - l(l+1)]\,y = 0,
\qquad j_l(x) = \sqrt{\frac{\pi}{2x}}\,J_{l+1/2}(x),\quad y_l(x) = \sqrt{\frac{\pi}{2x}}\,Y_{l+1/2}(x).
$$

Main properties [2, §10.49–§10.53, §10.60; 14, §14.7; 32, App. B; 12, ch. 10]:

* Elementary closed forms: $j_0 = \dfrac{\sin x}{x}$, $j_1 = \dfrac{\sin x}{x^2} - \dfrac{\cos x}{x}$, $y_0 = -\dfrac{\cos x}{x}$, $y_1 = -\dfrac{\cos x}{x^2} - \dfrac{\sin x}{x}$; in general (Rayleigh) $j_l = (-x)^l\big(\tfrac1x\tfrac{d}{dx}\big)^l\tfrac{\sin x}{x}$.
* Recurrence (for both $j_l$ and $y_l$): $f_{l+1} = \dfrac{2l+1}{x}f_l - f_{l-1}$; derivative $j_l' = j_{l-1} - \tfrac{l+1}{x}j_l$.
* Small-$x$ series: $j_l(x) = \dfrac{x^l}{(2l+1)!!}\Big[1 - \dfrac{x^2}{2(2l+3)} + \dots\Big]$.
* Cross product: $j_l(x)\,y_{l-1}(x) - j_{l-1}(x)\,y_l(x) = x^{-2}$ [2, §10.50].
* Plane-wave expansion: $e^{ikz} = \sum_l i^l(2l+1)j_l(kr)P_l(\cos\theta)$ [2, §10.60] — the basis of partial-wave scattering theory [33, §6.4].
* Zeros $z_{l,s}$ of $j_l$: $z_{0,s} = s\pi$; they interlace and determine the spectrum of the spherical well.

```{figure} /special-functions/_img/python-ch4_functions.png
:alt: jl with its first zeros, and the singular yl.
:width: 100%
:align: center

$j_l$ with its first zeros, and the singular $y_l$.
```
