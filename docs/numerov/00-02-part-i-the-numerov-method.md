# Part I — The Numerov method

## The mathematical problem

Numerov’s method (Boris Numerov, 1924) integrates second-order linear ODEs **without a first-derivative term**,

$$
y''(x) = - g(x)\, y(x) + s(x),
$$python

which is exactly the structure of the one-dimensional (or radial) Schrödinger equation with $`g = k^{2}`$, $`s = 0`$. It is a three-point, two-step, **fourth-order** method that costs essentially the same as the simplest second-order finite-difference scheme.

## Derivation

Introduce a uniform grid $`x_{n} = x_{0} + nh`$ and write $`y_{n} = y\left( x_{n} \right)`$. Taylor-expand forwards and backwards:

$$
y_{n \pm 1} = y_{n} \pm hy'_{n} + \frac{h^{2}}{2}y''_{n} \pm \frac{h^{3}}{6}y'''_{n} + \frac{h^{4}}{24}y_{n}^{(4)} \pm \frac{h^{5}}{120}y_{n}^{(5)} + \frac{h^{6}}{720}y_{n}^{(6)} + \ldots
$$python

Adding the two expansions, **all odd derivatives cancel**:

$$
y_{n + 1} - 2y_{n} + y_{n - 1} = h^{2}y''_{n} + \frac{h^{4}}{12}y_{n}^{(4)} + \frac{h^{6}}{360}y_{n}^{(6)} + O\left( h^{8} \right).
$$python

Truncating after $`h^{2}y''_{n}`$ gives the ordinary second-order central difference. Numerov’s trick is to keep the $`h^{4}`$ term and *eliminate* the fourth derivative by applying the same central difference to $`y''`$ itself:

$$
y_{n}^{(4)} = \frac{y''_{n + 1} - 2y''_{n} + y''_{n - 1}}{h^{2}} - \frac{h^{2}}{12}y_{n}^{(6)} + O\left( h^{4} \right).
$$python

Substituting this into the previous equation:

$$
y_{n + 1} - 2y_{n} + y_{n - 1} = \frac{h^{2}}{12}\left( y''_{n + 1} + 10\, y''_{n} + y''_{n - 1} \right) - \frac{h^{6}}{240}\, y_{n}^{(6)} + O\left( h^{8} \right).
$$python

Now use the differential equation, $`y'' = - g\, y`$, at the three nodes. Collecting the unknown $`y_{n + 1}`$ on the left gives the **Numerov recursion**:

$$
\boxed{\mspace{6mu} y_{n + 1}\left( 1 + \frac{h^{2}}{12}g_{n + 1} \right) = 2\, y_{n}\left( 1 - \frac{5h^{2}}{12}g_{n} \right) - y_{n - 1}\left( 1 + \frac{h^{2}}{12}g_{n - 1} \right)\mspace{6mu}}
$$python

With the abbreviation $`c_{n} = 1 + h^{2}g_{n}/12`$ this is written compactly — and this is literally the line that appears in every code of this unit —

$$
y_{n + 1} = \frac{\left( 12 - 10\, c_{n} \right)\, y_{n} - c_{n - 1}\, y_{n - 1}}{c_{n + 1}}.
$$python

The same formula run “backwards” (solve for $`y_{n - 1}`$) integrates from right to left; this is used in Problems 2 and 3.

<figure>
<img src="docs/numerov/media/media/image2.png" style="width:5.83333in;height:2.2037in" alt="Illustration of the Numerov stencil. Two known values (blue) and the potential at three points give the new value (orange). The weights 1–10–1 of the k^2\psi terms are what raise the accuracy from second to fourth order." />
<figcaption><p>Illustration of the Numerov stencil. Two known values (blue) and the potential at three points give the new value (orange). The weights 1–10–1 of the <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msup><mi>k</mi><mn>2</mn></msup><mi>ψ</mi></mrow><annotation encoding="application/x-tex">k^{2}\psi</annotation></semantics></math> terms are what raise the accuracy from second to fourth order.</p></figcaption>
</figure>

## Physical and geometrical interpretation

- The left-hand side $`y_{n + 1} - 2y_{n} + y_{n - 1}`$ measures the **curvature** of $`\psi`$ on the grid. The Schrödinger equation says that curvature equals $`- k^{2}\psi`$: the wavefunction bends *towards* the axis where $`E > V`$ (oscillation) and *away* from it where $`E < V`$ (exponential behaviour).
- Plain finite differences evaluate that curvature only at the centre point. Numerov averages it with weights $`1:10:1`$ — a Simpson-like weighting — so that the leading error term cancels.
- Because the scheme is linear in $`y`$, the overall scale of the starting values is irrelevant: a wavefunction is defined up to a constant, which is fixed afterwards by **normalisation**.

## Error of the method

**Local truncation error.** One step commits an error

$$
\tau = - \frac{h^{6}}{240}\,\psi^{(6)}\left( x_{n} \right) + O\left( h^{8} \right).
$$python

**Global error.** The local error is a defect in a *second-difference* equation. Dividing by $`h^{2}`$ it acts like a spurious source of size $`\tau/h^{2} = O\left( h^{4} \right)`$ in $`\psi''`$, which, integrated twice over a fixed interval, produces a global error

$$
\varepsilon_{\text{global}} = O\left( h^{4} \right).
$$python

Halving $`h`$ therefore reduces the error by $`2^{4} = 16`$. The observed ratio 16 is the fingerprint we look for in all convergence tables of this unit.

**Starting-value error.** An error $`\delta`$ in the second starting value $`y_{1}`$ is equivalent to an error $`\delta/h`$ in the initial slope, which propagates to a global error $`O(\delta/h)`$. To keep fourth-order accuracy one needs $`\delta = O\left( h^{5} \right)`$. A first-order Taylor start $`y_{1} = y_{0} + hy'_{0}`$ has $`\delta = O\left( h^{3} \right)`$ and spoils the method down to $`O\left( h^{2} \right)`$ — demonstrated numerically in Problem 1.

**Phase (dispersion) error.** For constant $`k`$ the exact discrete solution is $`e^{\pm ik_{h}x}`$ with

$$
\cos\left( k_{h}h \right) = \frac{1 - \frac{5}{12}(kh)^{2}}{1 + \frac{1}{12}(kh)^{2}}\quad \Rightarrow \quad k_{h} = k\left\lbrack 1 + \frac{(kh)^{4}}{480} + \ldots \right\rbrack.
$$python

The numerical wave runs slightly faster than the true wave; after a distance $`X`$ the phase error is $`k^{5}h^{4}X/480`$. Rule of thumb: use at least 20–30 grid points per de Broglie wavelength.

**Round-off error.** Every step adds an error of order machine precision $`\epsilon \approx 10^{- 16}`$ times $`|\psi|`$. Accumulated over $`N \propto 1/h`$ steps of a second-order recursion, the round-off contribution grows roughly like $`\epsilon/h^{2}`$. Total error $`\approx Ah^{4} + B\epsilon/h^{2}`$ therefore has a minimum; below an optimal $`h`$ (here around $`h \sim 10^{- 3}`$) refining the grid makes things *worse*. All convergence plots below show this floor at the level $`10^{- 11}`$–$`10^{- 12}`$.

## Strengths and faults (limitations) of the Numerov method

The method is elegant and accurate, *nevertheless* it has well-defined faults which every user must know. Each of them is met — and cured — in one of the three problems.

| **\#** | **Fault / limitation** | **Consequence** | **Cure used in this unit** |
|----|----|----|----|
| 1 | Only for $`y'' = - gy + s`$ (no $`y'`$ term) | Equations with first derivatives must first be transformed (e.g. $`R(r) = u(r)/r`$ in the radial problem) | All three problems already have this form |
| 2 | Not self-starting: needs $`y_{0}`$ **and** $`y_{1}`$ | An inaccurate $`y_{1}`$ degrades the order from 4 to 2 | Exact or asymptotic start values (Problem 1, Part A) |
| 3 | Assumes a smooth potential: $`\psi^{(6)}`$ must exist | A step in $`V`$ (barrier edge) drops the order to 2 | Edge nodes, one-sided $`V`$, jump correction (Problem 2) |
| 4 | Unstable when integrating **into** a classically forbidden region | Growing exponential $`e^{+ \kappa x}`$ swamps the physical decaying one | Two-sided shooting with matching (Problem 3) |
| 5 | Requires $`c_{n} = 1 + h^{2}k_{n}^{2}/12 \neq 0`$ | For deep forbidden regions with coarse $`h`$ the scheme breaks down | Choose $`h`$ so that $`h^{2}k^{2} \gg - 12`$ (i.e. small in magnitude) |
| 6 | Uniform grid only | Singular or long-range potentials need very many points | (Logarithmic grid + change of variable — not needed here) |
| 7 | It is an *integrator*, not an eigenvalue solver | Energies must be found by shooting + root finding; levels can be missed | Energy scan + bisection + node counting (Problems 1, 3) |
| 8 | Round-off floor | Error stops decreasing for very small $`h`$ | Use $`h`$ near the optimum; Richardson extrapolation |
| 9 | Free-particle (continuum) states are not square-integrable | $`\int\psi^{*}\psi\, dx`$ diverges | Box normalisation (Problem 1) or flux normalisation (Problem 2) |

## How eigenvalues are found: the shooting idea

For a bound state the energy is unknown. We guess $`E`$, integrate from one boundary where $`\psi`$ is known, and check whether the other boundary condition is satisfied. The miss distance is a continuous function of $`E`$ whose zeros are the eigenvalues. They are bracketed by a coarse scan and refined by bisection, which halves the uncertainty in each step and cannot fail once a sign change is found.

<figure>
<img src="docs/numerov/media/media/image3.png" style="width:5.83333in;height:2.1in" alt="The shooting method for a particle in a box: (a) trial solutions for three energies, (b) the end value \psi(L;E) as a function of the trial energy; its zeros are the eigenvalues." />
<figcaption aria-hidden="true"><p>The shooting method for a particle in a box: (a) trial solutions for three energies, (b) the end value <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>ψ</mi><mo stretchy="false" form="prefix">(</mo><mi>L</mi><mo>;</mo><mi>E</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">\psi(L;E)</annotation></semantics></math> as a function of the trial energy; its zeros are the eigenvalues.</p></figcaption>
</figure>

## Generic logic chart of the Numerov integrator

<figure>
<img src="docs/numerov/media/media/image4.png" style="width:3.46528in;height:4.62376in" alt="Logic chart of the Numerov integrator used as a subroutine by all three programs." />
<figcaption aria-hidden="true"><p>Logic chart of the Numerov integrator used as a subroutine by all three programs.</p></figcaption>
</figure>

## Tools for verification and error analysis used throughout

**Normalisation** with the composite Simpson rule (error $`O\left( h^{4} \right)`$, consistent with Numerov):

$$
\int_{x_{0}}^{x_{N}}|\psi|^{2}dx \approx \frac{h}{3}\left\lbrack \,\left| \psi_{0} \right|^{2} + 4\sum_{\text{odd }n}^{}\left| \psi_{n} \right|^{2} + 2\sum_{\text{even }n}^{}\left| \psi_{n} \right|^{2} + \left| \psi_{N} \right|^{2} \right\rbrack,\quad\quad\psi \leftarrow \frac{\psi}{\sqrt{\int|\psi|^{2}dx}}.
$$python

**Observed order of convergence.** If $`\varepsilon(h) \approx Ch^{p}`$ then $`\log\varepsilon = logC + p\log h`$; $`p`$ is obtained as the least-squares slope of a log–log plot, or from two successive grids as $`p = \log_{2}\left\lbrack \varepsilon(h)/\varepsilon(h/2) \right\rbrack`$.

**Richardson extrapolation.** Knowing $`p = 4`$, two calculations with steps $`h`$ and $`h/2`$ are combined into an improved estimate

$$
E_{R} = \frac{2^{4}E(h/2) - E(h)}{2^{4} - 1} = \frac{16\, E(h/2) - E(h)}{15},
$$

which removes the leading $`h^{4}`$ error term.

**Other checks.** Orthogonality $`\langle\psi_{i}|\psi_{j}\rangle = \delta_{ij}`$, the virial theorem (Problem 3) and flux conservation $`R + T = 1`$ (Problem 2).
