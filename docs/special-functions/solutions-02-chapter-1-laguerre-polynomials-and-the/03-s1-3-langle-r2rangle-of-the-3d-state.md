# S1.3 — $\langle r^2\rangle$ of the 3d state

The exact value is $\frac{n^2}{2Z^2}[5n^2+1-3l(l+1)] = \frac{9}{2}(45+1-18) = 126$. Numerov ($h = 0.01$, Frobenius start, two-sided shooting) gives $E = -0.0555555555556$ ($|\Delta E| = 2\times10^{-13}$), and $\langle r^2\rangle = \int_0^R u^2r^2\,dr = 125.999999999$ by Simpson's rule (relative error $8\times10^{-12}$); also $\langle r\rangle = 10.5 = [3n^2-l(l+1)]/2$.

```{runcode} python
:file: special-functions/exercises/ch1_ex3.py
```
