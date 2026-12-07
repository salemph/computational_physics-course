# 1.2 The physics: hydrogen atom

For $V = -Z/r$ the separation $\psi = R_{nl}(r)Y_{lm}(\theta,\phi)$, $u = rR$, gives

$$
u'' = \left[\frac{l(l+1)}{r^2} - \frac{2Z}{r} - 2E\right]u, \qquad u(0)=0,\ u(\infty)=0 .
$$

Writing $u = \rho^{l+1}e^{-\rho/2}f(\rho)$, $\rho = 2Zr/n$, turns this into the Laguerre equation with $\alpha = 2l+1$; normalisability forces $f$ to be a polynomial, which quantises the energy [26, §1–3; 27, §36; 28, §4.2; 2, §18.39]:

$$
E_n = -\frac{Z^2}{2n^2},\qquad
R_{nl}(r) = \sqrt{\left(\frac{2Z}{n}\right)^3\frac{(n-l-1)!}{2n\,(n+l)!}}\;e^{-\rho/2}\rho^{l}\,L_{n-l-1}^{(2l+1)}(\rho),\quad n = l+1, l+2, \dots
$$

Exact expectation values used for verification [26, §3]: $\langle r\rangle = \tfrac{1}{2Z}[3n^2 - l(l+1)]$, $\langle r^2\rangle = \tfrac{n^2}{2Z^2}[5n^2+1-3l(l+1)]$, $\langle 1/r\rangle = Z/n^2$, virial theorem $\langle V\rangle = 2E$.
