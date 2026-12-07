# 0.1 The linear Boltzmann transport equation

Neutrons do not interact with each other, so their population obeys a *linear* balance equation in the six-dimensional phase space of position $\mathbf{r}$, direction $\Omega$ and energy $E$. In steady state, with isotropic fission emission \[1, Sec. 1-5\]:

$$\Omega \cdot \nabla\psi\left( \mathbf{r},\Omega,E \right) + \Sigma_{t}\left( \mathbf{r},E \right)\,\psi = \int_{0}^{\infty}\int_{4\pi}^{}\Sigma_{s}\left( \mathbf{r},E\prime \rightarrow E,\Omega\prime \cdot \Omega \right)\,\psi\left( \mathbf{r},\Omega\prime,E\prime \right)\, d\Omega\prime dE\prime + \frac{\chi(E)}{4\pi k}\int_{0}^{\infty}\nu\Sigma_{f}\left( \mathbf{r},E\prime \right)\phi\left( \mathbf{r},E\prime \right)\, dE\prime + \frac{S\left( \mathbf{r},E \right)}{4\pi} \tag{0.1}$$

The left side is loss by streaming and collision; the right side is gain by in-scattering, fission and an external source $S$. Two classes of problem follow:

-   **Fixed-source problems** ($S \neq 0$, no $1/k$): shielding, detector response, the Cf-252 problem of Chapter 7. In a subcritical medium the solution is unique.
-   **Eigenvalue problems** ($S = 0$): find the largest $k$ for which a non-negative solution exists. $k = 1$ is criticality; the eigenfunction is the fundamental-mode flux (the Godiva problem).

With the vacuum boundary condition $\psi\left( \mathbf{r}_{s},\Omega,E \right) = 0$ for $\Omega \cdot \mathbf{n} < 0$, Eq. (0.1) is well posed \[1, Sec. 1-5\]. The **adjoint** equation \[1, Sec. 1-6\] reverses the direction of streaming and scattering; its solution $\psi^{\dagger}$ is the *importance* of a neutron to a chosen response and is the key to perturbation theory and to the hybrid methods of Chapter 8 \[13\].

**One-group, one-dimensional form.** Integrating over energy with isotropic scattering, and restricting to a slab, gives the equation solved by most codes in these notes:

$$\mu\frac{\partial\psi(x,\mu)}{\partial x} + \Sigma_{t}\psi(x,\mu) = \frac{1}{2}\left\lbrack \Sigma_{s}\phi(x) + \frac{\nu\Sigma_{f}}{k}\phi(x) + S(x) \right\rbrack,\quad\quad\phi(x) = \int_{- 1}^{1}\psi(x,\mu)\, d\mu. \tag{0.2}$$

**Integral form.** Treating the right-hand side of (0.2) as a known emission density $q(x)$ and integrating along the characteristic gives the integral transport equation \[1, Secs. 5-2 and 5-3\]

$$\phi(x) = \int\frac{1}{2}E_{1}\left( \Sigma_{t}|x - x\prime| \right)\, q(x\prime)\, dx\prime,\quad\quad E_{n}(z) = \int_{1}^{\infty}e^{- zt}t^{- n}dt\quad\text{(DLMF 8.19 [9])}. \tag{0.3}$$

Equation (0.2) is the starting point of the discrete-ordinates, $P_{N}$ and finite-element methods; Eq. (0.3) is the starting point of the collision-probability method and — read as an expectation over random flights — of Monte Carlo.
