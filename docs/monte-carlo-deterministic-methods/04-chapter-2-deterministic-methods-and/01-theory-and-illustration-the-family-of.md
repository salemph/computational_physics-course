# 2.1 (a) Theory and illustration: the family of deterministic solvers

A deterministic method replaces the continuous phase space of Eq. (0.1) by a finite set of unknowns and solves the resulting algebraic system. The choices are made variable by variable \[1, Chs. 2–6\], \[3, Chs. 4, 5, 7\].

**Energy — the multigroup approximation** \[1, Sec. 2-2\]. Energy is divided into $G$ groups; cross sections are flux-weighted averages within each group. The result is a set of coupled one-speed equations, solved by *outer* iterations over fission (power iteration) and *inner* iterations over within-group scattering. All codes in this chapter are one-group, which isolates the angular and spatial approximations; the multigroup structure adds only a loop.

**Angle — four routes.**

| **Method**                                        | **Angular representation**                                                                                           | **Strength**                                                               | **Weakness**                                                           |
|------------------|------------------|------------------|------------------|
| Diffusion ($P_{1}$)                               | $\psi \approx \frac{1}{4\pi}\left( \phi + 3\Omega \cdot \mathbf{J} \right)$, Fick’s law $\mathbf{J} = - D\nabla\phi$ | cheap, smooth, the workhorse of core design \[3, Ch. 5\]                   | wrong near boundaries, sources, voids, strong absorbers; small systems |
| $P_{N}$ (spherical harmonics)                     | Legendre / spherical-harmonic expansion to order $N$ \[1, Sec. 3-2\]                                                 | rotationally invariant: no ray effects                                     | coupled equations, oscillatory (Gibbs) solutions in voids              |
| $S_{N}$ (discrete ordinates)                      | collocation at $N$ directions $\mu_{n}$ with weights $w_{n}$ \[1, Chs. 3–4\]                                         | simple sweeps, any order, the production method (PARTISN, Denovo, XSDRNPM) | ray effects in 2-D/3-D, negative fluxes                                |
| Integral transport / collision probabilities (CP) | angle integrated analytically, Eq. (0.3) \[1, Ch. 5\]                                                                | exact in angle for flat sources; lattice-cell codes                        | dense $N_{regions}^{2}$ matrices; geometry-specific kernels            |

Two further families are described briefly. The **even-parity / finite-element** method \[1, Ch. 6\] splits $\psi$ into even and odd parts in $\Omega$, giving a second-order, self-adjoint equation that is discretised by variational finite elements — attractive for unstructured meshes. The **method of characteristics** (MOC) integrates the transport equation exactly along many parallel tracks across a flat-source mesh; it is the standard method of modern lattice codes. **Nodal methods** \[3, Ch. 5, subsections on iterative solution and nodal methods, pp. 188–200\] solve diffusion (or simplified transport) on coarse nodes using transverse integration and polynomial or analytic expansions.

**Space.** Finite differences (diamond difference for $S_{N}$), finite volumes (our diffusion code), finite elements (even parity), flat-source regions (CP, MOC).

**Iteration and acceleration** \[1, Sec. 3-5\], \[8\]. The source iteration converges with spectral radius $\rho = c$ for an infinite medium; it is hopeless for $c \rightarrow 1$. Diffusion synthetic acceleration (DSA) corrects each transport sweep with a diffusion solve and reduces $\rho$ to at most $0.2247c$ \[8\]. Coarse-mesh rebalance, the $P_{1}$ synthetic acceleration of Voloschenko consistent with weighted nodal schemes \[10\], and Krylov methods are alternatives.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId76.png
:alt: Logic of a discrete-ordinates k-eigenvalue solver: outer power iteration, inner source iteration, sweeps, optional DSA (snslab.py / snslab.f90).
:width: 80%
:align: center

Logic of a discrete-ordinates k-eigenvalue solver: outer power iteration, inner source iteration, sweeps, optional DSA (sn_slab.py / sn_slab.f90).
```
