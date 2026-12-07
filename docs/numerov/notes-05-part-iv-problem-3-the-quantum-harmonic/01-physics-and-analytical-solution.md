# Physics and analytical solution

$$
V(x) = \tfrac{1}{2}x^2,\qquad \psi'' = -(2E - x^2)\,\psi .
$$

Square-integrable solutions exist only for [5, §2.3; 18, ch. XII; 19, §18.3]

$$
E_n = n + \tfrac{1}{2},\qquad
\psi_n(x) = \frac{1}{\pi^{1/4}\sqrt{2^n n!}}\,H_n(x)\,e^{-x^2/2},\qquad n = 0,1,2,\dots
$$

with Hermite polynomials $H_0=1$, $H_1=2x$, $H_{n+1} = 2xH_n - 2nH_{n-1}$ [19, §18.9]. Useful exact properties for verification:

* normalisation and orthogonality $\langle\psi_m|\psi_n\rangle = \delta_{mn}$;
* $\psi_n$ has exactly $n$ nodes (oscillation theorem);
* **virial theorem** [6, §2.3; 5, §2.3]: $\langle T\rangle = \langle V\rangle = E_n/2$;
* classical turning points $x_t = \pm\sqrt{2E}$; beyond them $\psi \sim e^{-x^2/2}$ decays.
