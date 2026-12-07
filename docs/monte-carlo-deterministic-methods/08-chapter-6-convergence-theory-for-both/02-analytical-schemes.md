# 6.2 (b) Analytical schemes

**Consistency and stability of three streaming schemes.** For $\mu\psi\prime + \psi = 0$ on cells of optical width $\tau$, writing $r = \tau/\mu$,

$$\text{explicit Euler: }\psi_{i + 1} = (1 - r)\psi_{i},\quad\quad\text{implicit (step): }\psi_{i + 1} = \frac{\psi_{i}}{1 + r},\quad\quad\text{diamond: }\psi_{i + 1} = \frac{1 - r/2}{1 + r/2}\psi_{i}. \tag{6.2}$$

All three are consistent with $e^{- r}$ (truncation errors $O\left( r^{2} \right)$, $O\left( r^{2} \right)$, $O\left( r^{3} \right)$ per cell, i.e. orders 1, 1, 2). Stability requires the amplification factor to have modulus $\leq 1$: implicit and diamond satisfy this for every $r$ (A-stable); explicit Euler only for $r \leq 2$. By Lax, explicit Euler converges only once the mesh is fine enough — and gives nonsense before that.

**Richardson extrapolation and the grid convergence index.** With results $u_{1},u_{2},u_{3}$ on meshes refined by a factor 2, the observed order is $p = \log_{2}\frac{u_{3} - u_{2}}{u_{2} - u_{1}}$, the extrapolated value $u_{\infty} \approx u_{1} + \frac{u_{1} - u_{2}}{2^{p} - 1}$, and Roache’s grid convergence index \[22\]

$$GCI = F_{s}\frac{\left| \left( u_{1} - u_{2} \right)/u_{1} \right|}{2^{p} - 1},\quad\quad F_{s} = 1.25\ \text{(three meshes)}, \tag{6.3}$$

is a conservative relative error band for $u_{1}$.

**Coverage.** If the CLT holds, the interval $\bar{G} \pm \sigma$ contains $G$ with probability 0.683 and $\bar{G} \pm 2\sigma$ with 0.954. Measuring these frequencies over many independent replicas is the most direct test of a Monte Carlo error bar.
