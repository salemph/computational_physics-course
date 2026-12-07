# Derivation

Introduce a uniform grid $x_n = x_0 + n h$ and write $y_n = y(x_n)$. Taylor-expand forwards and backwards (the derivation follows [3; 10]):

$$
y_{n\pm1} = y_n \pm h y'_n + \frac{h^2}{2} y''_n \pm \frac{h^3}{6} y'''_n + \frac{h^4}{24} y^{(4)}_n \pm \frac{h^5}{120} y^{(5)}_n + \frac{h^6}{720} y^{(6)}_n + \dots
$$

Adding the two expansions, **all odd derivatives cancel**:

$$
y_{n+1} - 2y_n + y_{n-1} = h^2 y''_n + \frac{h^4}{12} y^{(4)}_n + \frac{h^6}{360} y^{(6)}_n + O(h^8).
$$

Truncating after $h^2 y''_n$ gives the ordinary second-order central difference. Numerov's trick is to keep the $h^4$ term and *eliminate* the fourth derivative by applying the same central difference to $y''$ itself:

$$
y^{(4)}_n = \frac{y''_{n+1} - 2y''_n + y''_{n-1}}{h^2} - \frac{h^2}{12} y^{(6)}_n + O(h^4).
$$

Substituting this into the previous equation:

$$
y_{n+1} - 2y_n + y_{n-1} = \frac{h^2}{12}\left( y''_{n+1} + 10\,y''_n + y''_{n-1}\right) - \frac{h^6}{240}\,y^{(6)}_n + O(h^8).
$$

Now use the differential equation, $y'' = -g\,y$, at the three nodes. Collecting the unknown $y_{n+1}$ on the left gives the **Numerov recursion**:

$$
\boxed{\;
y_{n+1}\left(1 + \frac{h^2}{12} g_{n+1}\right) = 2\,y_n\left(1 - \frac{5h^2}{12} g_n\right) - y_{n-1}\left(1 + \frac{h^2}{12} g_{n-1}\right)
\;}
$$

With the abbreviation $c_n = 1 + h^2 g_n/12$ this is written compactly — and this is literally the line that appears in every code of this unit —

$$
y_{n+1} = \frac{(12 - 10\,c_n)\,y_n - c_{n-1}\,y_{n-1}}{c_{n+1}} .
$$

The same formula run "backwards" (solve for $y_{n-1}$) integrates from right to left; this is used in Problems 2 and 3.

```{figure} /numerov/_img/figures-fig_stencil.png
:alt: Illustration of the Numerov stencil. Two known values (blue) and the potential at three points give the new value (orange). The weights 1–10–1 of the k^2psi terms are what raise th
:width: 100%
:align: center

Illustration of the Numerov stencil. Two known values (blue) and the potential at three points give the new value (orange). The weights 1–10–1 of the $k^2\psi$ terms are what raise the accuracy from second to fourth order.
```
