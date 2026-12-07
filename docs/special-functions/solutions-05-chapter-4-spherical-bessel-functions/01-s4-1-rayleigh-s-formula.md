# S4.1 — Rayleigh's formula

$j_l = (-x)^l\left(\frac1x\frac{d}{dx}\right)^l\frac{\sin x}{x}$ and $y_l = -(-x)^l\left(\frac1x\frac{d}{dx}\right)^l\frac{\cos x}{x}$ give
$$j_2 = \Big(\frac{3}{x^3}-\frac1x\Big)\sin x - \frac{3}{x^2}\cos x,\qquad y_2 = -\Big(\frac{3}{x^3}-\frac1x\Big)\cos x - \frac{3}{x^2}\sin x,$$
and SymPy confirms $j_ly_{l-1} - j_{l-1}y_l = x^{-2}$ for $l = 1, 2, 3$ (and that $j_2$, $y_2$ agree with its own spherical Bessel functions).

```{runcode} python
:file: special-functions/exercises/ch4_ex1.py
```
