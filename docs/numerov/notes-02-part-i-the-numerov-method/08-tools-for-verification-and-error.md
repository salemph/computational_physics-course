# Tools for verification and error analysis used throughout

**Normalisation** with the composite Simpson rule [15, §4.1] (error $O(h^4)$, consistent with Numerov):

$$
\int_{x_0}^{x_N} |\psi|^2 dx \approx \frac{h}{3}\left[\,|\psi_0|^2 + 4\sum_{\text{odd } n}|\psi_n|^2 + 2\sum_{\text{even } n}|\psi_n|^2 + |\psi_N|^2\right],\qquad \psi \leftarrow \frac{\psi}{\sqrt{\int|\psi|^2dx}} .
$$

**Observed order of convergence.** If $\varepsilon(h) \approx C h^p$ then $\log\varepsilon = \log C + p\log h$; $p$ is obtained as the least-squares slope of a log–log plot, or from two successive grids as $p = \log_2[\varepsilon(h)/\varepsilon(h/2)]$.

**Richardson extrapolation** [16]. Knowing $p = 4$, two calculations with steps $h$ and $h/2$ are combined into an improved estimate

$$
E_R = \frac{2^4 E(h/2) - E(h)}{2^4 - 1} = \frac{16\,E(h/2) - E(h)}{15},
$$

which removes the leading $h^4$ error term.

**Other checks.** Orthogonality $\langle\psi_i|\psi_j\rangle = \delta_{ij}$, the virial theorem (Problem 3) and flux conservation $R+T=1$ (Problem 2).
