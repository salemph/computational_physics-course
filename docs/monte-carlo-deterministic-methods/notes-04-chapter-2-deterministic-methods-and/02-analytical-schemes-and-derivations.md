# 2.2 (b) Analytical schemes and derivations

## 2.2.1 Legendre expansion, $P_{N}$ and diffusion

Expand the slab angular flux in Legendre polynomials, $\psi(x,\mu) = \sum_{l = 0}^{N}\frac{2l + 1}{2}\phi_{l}(x)P_{l}(\mu)$, with $\phi_{0} = \phi$ and $\phi_{1} = J$. The polynomials follow from the **generating function** (DLMF 18.12.11 \[9\])

$$\frac{1}{\sqrt{1 - 2\mu t + t^{2}}} = \sum_{l = 0}^{\infty}P_{l}(\mu)\, t^{l}, \tag{2.1}$$

whose derivative in $t$ gives the recurrence (DLMF 18.9.1)

$$(l + 1)P_{l + 1}(\mu) = (2l + 1)\,\mu P_{l}(\mu) - l\, P_{l - 1}(\mu). \tag{2.2}$$

Multiplying (0.2) by $P_{l}(\mu)$, integrating over $\mu$ and using (2.2) to remove $\mu P_{l}$ gives the $P_{N}$ equations

$$\frac{l + 1}{2l + 1}\frac{d\phi_{l + 1}}{dx} + \frac{l}{2l + 1}\frac{d\phi_{l - 1}}{dx} + \Sigma_{t}\phi_{l} = \Sigma_{s,l}\phi_{l} + \delta_{l0}\, Q,\quad\quad l = 0,\ldots,N,\ \ \phi_{N + 1} = 0. \tag{2.3}$$

For $N = 1$, with isotropic scattering, the $l = 1$ equation is Fick’s law $J = - \frac{1}{3\Sigma_{t}}\phi\prime$ and the $l = 0$ equation becomes the **diffusion equation**

$$- \frac{d}{dx}\left( D\frac{d\phi}{dx} \right) + \Sigma_{a}\phi = \frac{1}{k}\nu\Sigma_{f}\phi,\quad\quad D = \frac{1}{3\Sigma_{tr}}. \tag{2.4}$$

At a free surface the exact transport solution extrapolates linearly to zero at $z_{0} = 0.7104\,\lambda_{tr}$ \[3, Eq. 5-14\]; our solver uses the Marshak condition $\phi/2 + D\phi\prime = 0$ (i.e. $z_{0} = \frac{2}{3}\lambda_{tr}$), the natural boundary condition of $P_{1}$.

**Diffusion eigen-solution.** In a homogeneous bare body (2.4) reduces to the Helmholtz problem $\nabla^{2}\phi + B^{2}\phi = 0$ \[3, Ch. 5 §IV\]:

$$\text{slab: }\phi_{n} = \cos B_{n}x,\quad\tan\left( B_{n}a \right) = \frac{1}{2DB_{n}};\quad\quad\text{sphere: }\phi_{n} = \frac{\sin B_{n}r}{r},\quad 1 - B_{n}R\cot B_{n}R = \frac{R}{2D};\quad\quad k_{n} = \frac{\nu\Sigma_{f}}{\Sigma_{a} + DB_{n}^{2}}. \tag{2.5}$$

The eigenfunctions are orthogonal, $\int_{0}^{a}\cos B_{m}x\cos B_{n}x\, dx = 0$ for $m \neq n$, and complete; any initial flux in the power iteration decays towards $\phi_{0}$ as $\left( k_{1}/k_{0} \right)^{i}$.

## 2.2.2 Discrete ordinates and Gauss quadrature

Collocating (0.2) at $N$ directions and replacing $\int d\mu$ by $\sum_{n}^{}w_{n}$ gives the $S_{N}$ equations \[1, Sec. 3-2\]

$$\mu_{n}\frac{d\psi_{n}}{dx} + \Sigma_{t}\psi_{n} = \frac{1}{2}\left\lbrack \Sigma_{s}\sum_{m}^{}w_{m}\psi_{m} + \frac{\nu\Sigma_{f}}{k}\sum_{m}^{}w_{m}\psi_{m} + S \right\rbrack. \tag{2.6}$$

With **Gauss–Legendre** nodes — the zeros of $P_{N}$ — and weights $w_{n} = 2/\left\lbrack \left( 1 - \mu_{n}^{2} \right)P_{N}\prime\left( \mu_{n} \right)^{2} \right\rbrack$ (DLMF 3.5(v), 18.2) the quadrature integrates polynomials of degree $2N - 1$ exactly, and in slab geometry with isotropic scattering $S_{N}$ is equivalent to $P_{N - 1}$ \[1, Sec. 3-2\]. At a vacuum boundary, however, $\psi(\mu)$ is *discontinuous* at $\mu = 0$ (zero for incoming, finite for outgoing directions) and a full-range rule converges only algebraically. **Double-Gauss** (Gauss on each half-range) integrates half-range moments — the quantities that enter leakage — exactly and restores rapid convergence; this is demonstrated in Section 2.6.

## 2.2.3 Diamond difference

Integrating (2.6) over cell $i$ of width $\Delta_{i}$ gives the exact balance \[1, Eqs. 3-36, 3-37\]

$$\mu_{n}\left( \psi_{i + 1/2,n} - \psi_{i - 1/2,n} \right) + \Sigma_{t}\Delta_{i}\psi_{i,n} = \Delta_{i}q_{i,n}, \tag{2.7}$$

and the **diamond-difference** closure $\psi_{i,n} = \frac{1}{2}\left( \psi_{i + 1/2,n} + \psi_{i - 1/2,n} \right)$ \[1, Eq. 3-39\] yields, for $\mu_{n} > 0$ \[1, Eqs. 3-40, 3-41\],

$$\psi_{i,n} = \frac{q_{i,n} + \frac{2\left| \mu_{n} \right|}{\Delta_{i}}\psi_{i - 1/2,n}}{\Sigma_{t} + \frac{2\left| \mu_{n} \right|}{\Delta_{i}}},\quad\quad\psi_{i + 1/2,n} = 2\psi_{i,n} - \psi_{i - 1/2,n}, \tag{2.8}$$

and the mirror image for $\mu_{n} < 0$ \[1, Eqs. 3-42, 3-43\].

```{figure} /monte-carlo-deterministic-methods/_img/media-rId82.png
:alt: Left: the eight S8 Gauss–Legendre directions; right: the diamond-difference cell, in which the cell-average flux is the mean of the two edge fluxes.
:width: 80%
:align: center

Left: the eight S_8 Gauss–Legendre directions; right: the diamond-difference cell, in which the cell-average flux is the mean of the two edge fluxes.
```

The scheme is second-order accurate and conserves particles, but for a source-free cell it predicts $\psi_{out}/\psi_{in} = (1 - \tau/2\mu)/(1 + \tau/2\mu)$, $\tau = \Sigma_{t}\Delta$, which is **negative** when $\tau > 2\mu$ (Section 2.7).

## 2.2.4 Fourier analysis of source iteration and DSA — the eigenvalues of the iteration

Consider an infinite homogeneous medium and an error mode $\epsilon^{\ell}(x) = \omega^{\ell}e^{i\lambda\Sigma_{t}x}$. One transport sweep multiplies it by \[8, Sec. 2\]

$$\omega_{SI}(\lambda) = c\int_{0}^{1}\frac{d\mu}{1 + \lambda^{2}\mu^{2}} = c\,\frac{\arctan\lambda}{\lambda},\quad\quad\rho_{SI} = \sup_{\lambda}\left| \omega_{SI} \right| = c\quad(\lambda \rightarrow 0). \tag{2.9}$$

The slowest error modes are the flat ($\lambda \rightarrow 0$) ones — exactly the modes that diffusion describes well. Adding the diffusion correction gives

$$\omega_{DSA}(\lambda) = cA - \frac{c\,(1 - cA)}{\lambda^{2}/3 + 1 - c},\quad\quad A = \frac{\arctan\lambda}{\lambda},\quad\quad\rho_{DSA} = \sup_{\lambda}\left| \omega_{DSA} \right| \leq 0.2247\, c, \tag{2.10}$$

which we evaluated numerically: $\rho_{DSA} = 0.0958,\ 0.1664,\ 0.1939,\ 0.2214,\ 0.2243$ for $c = 0.5,\ 0.8,\ 0.9,\ 0.99,\ 0.999$, approaching the bound $0.22467c$ as $c \rightarrow 1$ (where Eq. 2.10 reduces to $A - 3(1 - A)/\lambda^{2}$). These eigenvalues of the iteration operator are the theory against which the measured spectral radii of Section 2.6 are compared.

## 2.2.5 Collision probabilities

Dividing the slab into regions with flat emission density $q_{i}$, Eq. (0.3) becomes $\Sigma_{t}V_{j}\phi_{j} = \sum_{i}^{}P_{ij}V_{i}q_{i}$, where $P_{ij}$ is the probability that a neutron born uniformly and isotropically in region $i$ suffers its next collision in region $j$ \[1, Secs. 5-3, 5-6\]. For equal optical thicknesses $\tau$ and a gap of optical thickness $t$ between the regions,

$$P_{ii} = 1 - \frac{1}{\tau}\left\lbrack \frac{1}{2} - E_{3}(\tau) \right\rbrack,\quad\quad P_{ij} = \frac{1}{2\tau}\left\lbrack E_{3}(t) - 2E_{3}(t + \tau) + E_{3}(t + 2\tau) \right\rbrack, \tag{2.11}$$

with $E_{3}$ the exponential integral (DLMF 8.19 \[9\]). The $k$-eigenvalue follows from the dense generalised eigenproblem $\left( \Sigma_{t}I - \Sigma_{s}P^{T} \right)\phi = \frac{1}{k}\nu\Sigma_{f}P^{T}\phi$.

## 2.2.6 Transport eigenfunctions (Case’s method)

The source-free, one-group slab equation with isotropic scattering $c < 1$ has separable solutions $\psi = \phi_{\nu}(\mu)e^{- x/\nu}$ \[1, Sec. 3-2\]. The discrete pair $\pm \nu_{0}$ satisfies

$$1 = c\,\nu_{0}\tanh^{- 1}\left( \frac{1}{\nu_{0}} \right),\quad\quad\phi_{\nu_{0}}(\mu) = \frac{c\nu_{0}}{2\left( \nu_{0} - \mu \right)}, \tag{2.12}$$

while a continuum of singular eigenfunctions $\nu \in ( - 1,1)$ describes the boundary layers. Far from boundaries only $e^{- x/\nu_{0}}$ survives: $1/\nu_{0}$ is the exact *transport* inverse diffusion length. Comparing it with diffusion theory, $\kappa = \sqrt{3(1 - c)}\,\Sigma_{t}$, shows when diffusion is accurate:

| $c$                         | **0.3**  | **0.5**  | **0.9**  | **0.99** |
|-----------------------------|----------|----------|----------|----------|
| $\nu_{0}$ (transport)       | 1.002593 | 1.044382 | 1.903205 | 5.796729 |
| $1/\nu_{0}$                 | 0.9974   | 0.9575   | 0.5254   | 0.17251  |
| diffusion $\sqrt{3(1 - c)}$ | 1.4491   | 1.2247   | 0.5477   | 0.17321  |

*Table 2.1 — The discrete eigenvalue of the transport operator against its diffusion estimate (computed by root finding on Eq. 2.12).* Diffusion is excellent for weak absorption ($c \rightarrow 1$) and fails by 45% for strong absorbers.

## 2.2.7 Hydrogen as a matrix eigenproblem

With $r_{i} = ih$, the three-point formula $u''_{i} \approx \left( u_{i + 1} - 2u_{i} + u_{i - 1} \right)/h^{2}$ turns (0.4) into a symmetric tridiagonal eigenproblem

$$\mathbf{H}\mathbf{u} = E\mathbf{u},\quad\quad H_{ii} = \frac{1}{h^{2}} + \frac{l(l + 1)}{2r_{i}^{2}} - \frac{1}{r_{i}},\quad\quad H_{i,i \pm 1} = - \frac{1}{2h^{2}}, \tag{2.13}$$

with truncation error $O\left( h^{2} \right)$. Because $\mathbf{H}$ is real symmetric, its eigenvectors are exactly orthogonal in the discrete inner product $h\sum_{i}^{}u_{i}v_{i}$ — the discrete image of \[5, Eq. 4.90\]. The Numerov alternative, of order $h^{4}$, is in Appendix B.
