# 3.1 The function

Bessel's equation of order $\nu$ [2, §10.2; 36, ch. 3]

$$
x^2y'' + x\,y' + (x^2-\nu^2)\,y = 0
$$

has the solution regular at the origin

$$
J_\nu(x) = \sum_{k=0}^\infty \frac{(-1)^k}{k!\,\Gamma(k+\nu+1)}\Big(\frac x2\Big)^{2k+\nu}
$$

and a second solution $Y_\nu$ that is singular at $x=0$ ($Y_0\sim\tfrac2\pi\ln x$, $Y_n\sim -\tfrac{(n-1)!}{\pi}(2/x)^n$). For integer $n$ [2, §10.6, §10.9, §10.12, §10.17, §10.21; 36; 14, ch. 14; 12, ch. 9]:

* Recurrences: $J_{n-1}+J_{n+1} = \tfrac{2n}{x}J_n$, $\ J_{n-1}-J_{n+1} = 2J_n'$.
* Integral representation (Bessel): $J_n(x) = \dfrac1\pi\displaystyle\int_0^\pi\cos(n\tau - x\sin\tau)\,d\tau$.
* Generating function and Jacobi–Anger expansion: $e^{ix\sin\phi} = \sum_n J_n(x)e^{in\phi}$, hence $1 = J_0 + 2\sum_{k\ge1}J_{2k}$ and $\cos x = J_0 - 2J_2 + 2J_4 - \dots$
* Asymptotics: $J_n(x)\approx\sqrt{2/\pi x}\cos(x - n\pi/2 - \pi/4)$ for $x\gg n$; $J_n(x)\approx (x/2)^n/n!$ for $x\ll\sqrt{n+1}$.
* Zeros $j_{n,s}$ (McMahon's expansion [2, §10.21(vi); 36, §15.53]): $j_{n,s}\approx\beta - \dfrac{\mu-1}{8\beta} - \dfrac{4(\mu-1)(7\mu-31)}{3(8\beta)^3}$, $\beta = (s+\tfrac n2-\tfrac14)\pi$, $\mu = 4n^2$.
* Orthogonality on $[0,1]$: $\displaystyle\int_0^1 J_n(j_{n,s}r)J_n(j_{n,s'}r)\,r\,dr = \tfrac12 J_{n+1}(j_{n,s})^2\,\delta_{ss'}$.

```{figure} /special-functions/_img/python-ch3_functions.png
:alt: Jn with its first zeros, and the singular second solution Yn.
:width: 100%
:align: center

$J_n$ with its first zeros, and the singular second solution $Y_n$.
```
