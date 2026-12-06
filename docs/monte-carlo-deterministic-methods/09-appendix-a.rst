Appendix A — Worked Solutions to the Exercises
==============================================

Chapter 1
---------

**1.1 Uniform point in a sphere; point on its surface.** The fraction of
volume inside radius :math:`r` is :math:`F(r) = r^{3}/R^{3}`. Setting
:math:`F(r) = \xi` gives :math:`r = R\xi^{1/3}`; the direction of the
position vector is isotropic, :math:`\mu = 2\xi_{2} - 1`,
:math:`\varphi = 2\pi\xi_{3}`. A point *on* the surface has
:math:`r = R` and the same isotropic :math:`(\mu,\varphi)`, because the
area element :math:`R^{2}\, d\mu\, d\varphi` is uniform in :math:`\mu`
and :math:`\varphi`. (Sampling :math:`\theta` uniformly instead of
:math:`\mu` would crowd points at the poles — a common error.)

**1.2 Collision versus absorption estimator.** The collision density is
:math:`\Sigma_{t}\phi` and the absorption density
:math:`\Sigma_{a}\phi`. The expectations are
:math:`\int\frac{\nu\Sigma_{f}}{\Sigma_{t}}\Sigma_{t}\phi\, dV = \int\nu\Sigma_{f}\phi\, dV`
and
:math:`\int\frac{\nu\Sigma_{f}}{\Sigma_{a}}\Sigma_{a}\phi\, dV = \int\nu\Sigma_{f}\phi\, dV`:
identical. In a highly scattering medium
(:math:`\Sigma_{a} \ll \Sigma_{t}`) the absorption estimator scores
rarely (once per history) with a large value
:math:`\nu\Sigma_{f}/\Sigma_{a}`, the collision estimator often with the
small value :math:`\nu\Sigma_{f}/\Sigma_{t}`; the collision estimator
has the smaller variance. The track-length estimator
:math:`\sum\nu\Sigma_{f}\mathcal{l}` is usually best of all in optically
thin regions.

**1.3 Pure absorber.** The score is 1 with probability
:math:`p = e^{- T}` and 0 otherwise, so :math:`\sigma^{2} = p(1 - p)`
and the relative error of the mean is :math:`R = \sqrt{(1 - p)/(Np)}`.
For :math:`R = 0.01`, :math:`N = (1 - p)/\left( 10^{- 4}p \right)`:
:math:`T = 2`: :math:`6.4 \times 10^{4}`; :math:`T = 5`:
:math:`1.5 \times 10^{6}`; :math:`T = 10`: :math:`2.2 \times 10^{8}`
histories. The cost grows as :math:`e^{T}` — the deep-penetration
problem in its simplest form.

**1.4 Survival biasing and Russian roulette are unbiased.** At a
collision the analog game continues with weight 1 with probability
:math:`c`, expected outgoing weight :math:`c`; implicit capture
continues with weight :math:`c` with certainty — same expectation, so
every tally has the same mean. Russian roulette keeps a particle of
weight :math:`w < w_{low}` with probability :math:`w/w_{s}` and gives it
weight :math:`w_{s}`: expected weight
:math:`\left( w/w_{s} \right)w_{s} = w`. Both games preserve the
expected weight at every step, hence the expected score. For a pure
absorber :math:`c = 0`: implicit capture sets :math:`w = 0` at the first
collision, analog kills the particle — both score only uncollided
transmission, with the same variance and cost, so the FOM is unchanged.

**1.5 Local energy and its variance.** With
:math:`\psi = e^{- \alpha r}`,
:math:`\nabla^{2}\psi = \left( \alpha^{2} - 2\alpha/r \right)\psi`, so
:math:`H\psi/\psi = - \frac{1}{2}\left( \alpha^{2} - 2\alpha/r \right) - 1/r = - \alpha^{2}/2 + (\alpha - 1)/r`.
Under the density :math:`\propto r^{2}e^{- 2\alpha r}` (normalised:
:math:`4\alpha^{3}r^{2}e^{- 2\alpha r}`),
:math:`\langle r^{- 1}\rangle = \alpha` and
:math:`\langle r^{- 2}\rangle = 2\alpha^{2}`. Hence
:math:`E(\alpha) = - \alpha^{2}/2 + (\alpha - 1)\alpha = \alpha^{2}/2 - \alpha`
and
:math:`Var\left( E_{L} \right) = (\alpha - 1)^{2}\left( \langle r^{- 2}\rangle - \langle r^{- 1}\rangle^{2} \right) = \alpha^{2}(\alpha - 1)^{2}`.
Check against Table 1.2: :math:`\alpha = 0.9`: :math:`0.0081` (measured
0.0082); :math:`\alpha = 0.6`: 0.0576 (0.0523); :math:`\alpha = 1.4`:
0.314 (0.291). The measured values are slightly low for :math:`\alpha`
far from 1 because the :math:`1/r` score has a long tail that a finite
Metropolis run undersamples — Section 1.7, “heavy tails”.

**1.6 Gaussian trial function.** With :math:`\psi = e^{- \beta r^{2}}`:
:math:`\langle T\rangle = 3\beta/2` and
:math:`\langle V\rangle = - 2\sqrt{2\beta/\pi}`, so
:math:`E(\beta) = \frac{3\beta}{2} - 2\sqrt{\frac{2\beta}{\pi}}`.
Setting :math:`dE/d\beta = 0`: :math:`\beta^{*} = 8/(9\pi) = 0.28294`,
:math:`E^{*} = - 4/(3\pi) = - 0.42441` hartree, which lies
:math:`0.0756` hartree (15%) above the exact :math:`- 1/2` — the
variational bound is strict when the trial function has the wrong shape
(no cusp at :math:`r = 0`, wrong tail).
Var\ :math:`\left( E_{L} \right)` is non-zero for every :math:`\beta`.

**1.7 Dominance ratio.** For PUb,
:math:`D = 1/(3 \times 0.3264) = 1.0212` cm,
:math:`L^{2} = D/\Sigma_{a} = 10.09` cm\ :math:`^{2}`. With the Marshak
extrapolation :math:`a + \frac{2}{3}\lambda_{tr} = 62.04` cm,
:math:`B_{0} = \pi/(2 \times 62.04) = 0.02532` cm\ :math:`^{- 1}` and,
from Eq. (1.10),
:math:`DR = \left( 1 + L^{2}B_{0}^{2} \right)/\left( 1 + 9L^{2}B_{0}^{2} \right) = 0.951`.
Reducing a first-harmonic error by :math:`10^{- 3}` needs
:math:`g = ln10^{- 3}/ln0.951 \approx 138` generations, consistent with
the ≈ 100 generations the Shannon entropy needed to flatten in Section
1.7 (the starting error was not purely first harmonic).

**1.8 Multiplicity generating function.**
:math:`G(z) = \sum_{\nu = 0}^{6}p_{\nu}z^{\nu}`, :math:`G(1) = 1`.
:math:`G'(1) = \sum\nu p_{\nu} = \bar{\nu}`;
:math:`G''(1) = \sum\nu(\nu - 1)p_{\nu} = \overline{\nu(\nu - 1)}`.
Diven factor :math:`D = G''(1)/\left\lbrack G'(1) \right\rbrack^{2}`.
Variance of :math:`\nu`: :math:`G''(1) + G'(1) - G'(1)^{2}`.

Chapter 2
---------

**2.1** :math:`P_{1}` **equations and Marshak.** For :math:`N = 1`, Eq.
(2.3) with :math:`l = 0`: :math:`J' + \Sigma_{a}\phi = Q`; with
:math:`l = 1`: :math:`\frac{1}{3}\phi' + \Sigma_{t}J = 0`,
i.e. :math:`J = - D\phi'`. With
:math:`\psi = \frac{1}{2}(\phi + 3\mu J)`, the partial current entering
through the right face is
:math:`J^{-} = \int_{- 1}^{0}|\mu|\psi\, d\mu = \frac{\phi}{4} - \frac{J}{2}`.
Setting :math:`J^{-} = 0` gives :math:`J = \phi/2`,
i.e. :math:`- D\phi' = \phi/2`, the Marshak condition
:math:`\phi/2 + D\phi' = 0` used in diff1d and in the DSA solver.

**2.2 From the generating function.** At :math:`\mu = 1`:
:math:`\left( 1 - 2t + t^{2} \right)^{- 1/2} = (1 - t)^{- 1} = \sum t^{l}`,
so :math:`P_{l}(1) = 1`. Replacing :math:`\mu \rightarrow - \mu`,
:math:`t \rightarrow - t` leaves the left side unchanged, so
:math:`P_{l}( - \mu)( - t)^{l} = P_{l}(\mu)t^{l}`,
i.e. :math:`P_{l}( - \mu) = ( - 1)^{l}P_{l}(\mu)`. Differentiating
:math:`g = \left( 1 - 2\mu t + t^{2} \right)^{- 1/2}` in :math:`t`:
:math:`\left( 1 - 2\mu t + t^{2} \right)\,\partial_{t}g = (\mu - t)g`.
Inserting the series and equating the coefficients of :math:`t^{l}`
gives
:math:`(l + 1)P_{l + 1} - 2\mu lP_{l} + (l - 1)P_{l - 1} = \mu P_{l} - P_{l - 1}`,
i.e. Eq. (2.2).

**2.3 Gauss exactness.** Let :math:`p` have degree :math:`\leq 2N - 1`.
Divide by :math:`P_{N}`: :math:`p = qP_{N} + r` with
:math:`\deg q,degr \leq N - 1`. Then
:math:`\int_{- 1}^{1}p = \int qP_{N} + \int r = \int r` by orthogonality
of :math:`P_{N}` to all lower-degree polynomials, and
:math:`\sum w_{n}p\left( \mu_{n} \right) = \sum w_{n}r\left( \mu_{n} \right)`
because :math:`P_{N}\left( \mu_{n} \right) = 0`; the :math:`N`-point
interpolatory rule integrates the degree-:math:`(N - 1)` polynomial
:math:`r` exactly. A double-Gauss rule applies an :math:`N/2`-point
Gauss rule on each half-range; if :math:`\psi` is a polynomial of degree
:math:`\leq N - 2` on :math:`\lbrack 0,1\rbrack` then :math:`\mu\psi`
has degree :math:`\leq N - 1 \leq 2(N/2) - 1` and the half-range moment
is exact, *even though* :math:`\psi` jumps at :math:`\mu = 0`.

**2.4 Diamond-difference transmission.** With :math:`q = 0`, Eq. (2.8)
gives
:math:`\psi_{c} = \frac{2\mu/\Delta}{\Sigma_{t} + 2\mu/\Delta}\psi_{in}`
and
:math:`\psi_{out} = 2\psi_{c} - \psi_{in} = \frac{1 - \tau/2\mu}{1 + \tau/2\mu}\psi_{in}`.
The [1/1] Padé approximant of :math:`e^{- x}` is
:math:`(1 - x/2)/(1 + x/2)`: identical with :math:`x = \tau/\mu`. It is
second-order accurate for small :math:`x`, but negative for
:math:`x > 2`. The step-characteristic scheme uses the exact solution
for a flat source,
:math:`\psi_{out} = \psi_{in}e^{- x} + \frac{q}{\Sigma_{t}}\left( 1 - e^{- x} \right)`:
always positive, first-order accurate in thin cells.

**2.5 Fourier analysis.** Insert
:math:`\phi^{\mathcal{l}} = \omega^{\mathcal{l}}e^{i\lambda\Sigma_{t}x}`
into an infinite-medium sweep:
:math:`\psi = \frac{c\Sigma_{t}\phi/2}{\Sigma_{t}(1 + i\lambda\mu)}`,
and
:math:`\int_{- 1}^{1}\psi\, d\mu = c\phi\int_{0}^{1}\frac{d\mu}{1 + \lambda^{2}\mu^{2}} = c\frac{\arctan\lambda}{\lambda}\phi`:
Eq. (2.9). With :math:`\Sigma_{t} = 1` and
:math:`A = arctan\lambda/\lambda`, the sweep gives
:math:`\phi^{\mathcal{l +}1/2} = cA\,\phi^{\mathcal{l}}`. The DSA
correction solves
:math:`\left( \lambda^{2}/3 + 1 - c \right)f = c\left( \phi^{\mathcal{l +}1/2} - \phi^{\mathcal{l}} \right) = c(cA - 1)\phi^{\mathcal{l}}`
(diffusion operator with :math:`D = 1/3`, :math:`\Sigma_{a} = 1 - c`,
applied to the Fourier mode). Hence
:math:`\phi^{\mathcal{l +}1} = \phi^{\mathcal{l +}1/2} + f = \left\lbrack cA - c(1 - cA)/\left( \lambda^{2}/3 + 1 - c \right) \right\rbrack\phi^{\mathcal{l}}`,
Eq. (2.10) [8, Sec. 2]. For :math:`c = 1` it becomes
:math:`A - 3(1 - A)/\lambda^{2}`, whose modulus is largest at
:math:`\lambda^{*} \approx 2.53` with value 0.22467: the
worst-converging mode is a wavelength of about
:math:`2\pi/2.53 \approx 2.5` mean free paths — neither flat (handled by
diffusion) nor rapidly varying (damped by transport).

**2.6 Case eigenvalue for** :math:`c = 0.8`\ **.** Solving
:math:`1 = 0.8\,\nu_{0}\tanh^{- 1}\left( 1/\nu_{0} \right)` gives
:math:`\nu_{0} = 1.40763`, :math:`1/\nu_{0} = 0.71041`
(mfp\ :math:`^{- 1}`), against the diffusion value
:math:`\sqrt{3(1 - c)} = 0.77460`: diffusion over-estimates the decay
rate by 9%. For :math:`c \rightarrow 1`,
:math:`\nu_{0} \rightarrow \infty` and the expansion
:math:`\tanh^{- 1}\left( 1/\nu_{0} \right) = 1/\nu_{0} + 1/\left( 3\nu_{0}^{3} \right) + \ldots`
gives :math:`1 - c \approx c/\left( 3\nu_{0}^{2} \right)`,
i.e. :math:`1/\nu_{0} \approx \sqrt{3(1 - c)}`: the two agree because
long-wavelength transport solutions are diffusive.

**2.7 Diffusion critical half-thickness of Ua.** :math:`D = 1.0212` cm,
:math:`B^{2} = \left( \nu\Sigma_{f} - \Sigma_{a} \right)/D`,
:math:`B = 0.30965` cm\ :math:`^{- 1}`. (a) Marshak:
:math:`\tan(Ba) = 1/(2DB)` gives :math:`a = 3.2516` cm, **13% larger**
than the exact 2.872934 cm. (b) Extrapolation distance:
:math:`a = \pi/(2B) - 0.7104\lambda_{tr} = 2.8963` cm, only **0.8%
larger**. The transport-corrected extrapolation length [3, Eq. 5-14]
removes most of the boundary error; the Marshak condition (natural for
:math:`P_{1}`, used in our code) is cruder — this explains much of the
9% :math:`k` error of Table 2.3.

**2.8 Spherical** :math:`S_{N}`\ **.**
:math:`\frac{\mu}{r^{2}}\partial_{r}\left( r^{2}\psi \right) + \frac{1}{r}\partial_{\mu}\left\lbrack \left( 1 - \mu^{2} \right)\psi \right\rbrack + \Sigma_{t}\psi = q`
(conservative form) [1, Sec. 4-4]. The :math:`\mu`-derivative is
differenced with angular-redistribution coefficients
:math:`\alpha_{n \pm 1/2}` fixed by requiring that a flat flux be
preserved; the sweep in angle starts at :math:`\mu = - 1`, where the
redistribution term vanishes. The starting direction is solved as a
slab-like equation, then the angular diamond relation
:math:`\psi_{n} = \frac{1}{2}\left( \psi_{n - 1/2} + \psi_{n + 1/2} \right)`
advances to the next ordinate. At :math:`r = 0` the inward-moving flux
is reflected.

Chapter 3
---------

**3.1 Homogeneous solution and stability of the** :math:`E_{n}`
**recurrence.** The homogeneous recurrence
:math:`y_{n + 1} = - \frac{x}{n}y_{n}` has the solution
:math:`y_{n} = \frac{( - x)^{n - 1}}{(n - 1)!}y_{1}`,
i.e. :math:`\propto ( - x)^{n}/n!`. An error committed at step :math:`m`
evolves as this homogeneous solution, so in forward recurrence it is
multiplied by :math:`\prod_{j = m}^{n - 1}(x/j)`: once :math:`n > x`
every factor is below one and the error decays faster than
:math:`E_{n}(x)` itself (which falls only like :math:`e^{- x}/(x + n)`).
Hence :math:`E_{n}` is the *dominant* solution in the forward direction,
and forward recurrence is stable; backward the multipliers :math:`j/x`
exceed one for :math:`j > x` and the error grows — exactly what the
figure of Section 3.6 shows.

**3.2 Cost of skip-ahead.** Writing :math:`k = \sum_{j}^{}k_{j}2^{j}`
with :math:`\lfloor\log_{2}k\rfloor + 1` bits, square-and-multiply
performs one squaring per bit and one extra multiplication per non-zero
bit: at most :math:`2\lceil\log_{2}k\rceil` products. For
:math:`k = 10^{12}` (40 bits, 13 of them non-zero): 40 squarings + 13
multiplications + 1 final product with :math:`x_{n}` = 54 modular
products, against :math:`10^{12}` for stepping.

**3.3 Collision orders needed for** :math:`10^{- 6}`\ **.** With
:math:`T_{n} \approx T_{10}\rho^{\, n - 10}`, :math:`T_{10} = 0.003362`,
:math:`\rho = 0.704717`, the tail after :math:`N` is
:math:`T_{N}\rho/(1 - \rho)`. Requiring it below :math:`10^{- 6}` gives
:math:`N \geq 10 + ln\left\lbrack 10^{- 6}(1 - \rho)/\left( \rho T_{10} \right) \right\rbrack/ln\rho \approx 35.7`,
i.e. **36 collision orders**.

**3.4 Infinite-medium Neumann series.** A unit isotropic source gives
uncollided collision density 1 (per cm³ per source neutron, all neutrons
collide eventually); each collision re-emits a fraction :math:`c`, so
the :math:`n`-th collision density is :math:`c^{n}`. The total collision
density is :math:`\sum c^{n} = 1/(1 - c)` and :math:`\phi =` collision
density\ :math:`/\Sigma_{t} = \frac{1}{\Sigma_{t}(1 - c)} = \frac{1}{\Sigma_{a}}`.
The series converges because :math:`\rho = c < 1`, the infinite-medium
spectral radius of source iteration.

**3.5 Sturm sequence.** Gaussian elimination without pivoting on the
tridiagonal :math:`\mathbf{H} - \lambda\mathbf{I}` produces pivots
:math:`q_{1} = d_{1} - \lambda`,
:math:`q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}`. Then
:math:`\mathbf{H} - \lambda\mathbf{I} = \mathbf{LD}\mathbf{L}^{T}` with
:math:`\mathbf{D} = diag\left( q_{i} \right)`. By Sylvester’s law of
inertia :math:`\mathbf{H} - \lambda\mathbf{I}` and :math:`\mathbf{D}`
have the same number of negative eigenvalues, so the number of negative
pivots equals the number of eigenvalues of :math:`\mathbf{H}` below
:math:`\lambda` — the counting function used for bisection in
fd_hydrogen.f90.

Chapter 4
---------

**4.1 Asymptotic flux.** For hydrogen (:math:`\alpha = 0`) without
absorption, Eq. (4.1) reads
:math:`F(E) = \int_{E}^{\infty}F(E')\, dE'/E'` for :math:`E` well below
the source. Trying :math:`F = S_{0}/E`:
:math:`\int_{E}^{\infty}S_{0}E'^{- 2}dE' = S_{0}/E`. ✓. With
:math:`u = ln\left( E_{s}/E \right)`,
:math:`\phi(u) = E\phi(E) = F(E)E/\Sigma_{t} = S_{0}/\Sigma_{t}`:
constant per unit lethargy.

**4.2 Area conservation and** :math:`I_{\infty}`\ **.**
:math:`\int\psi\, dx = \frac{\xi}{2\sqrt{\pi}}\int\int\frac{e^{- \xi^{2}(x - y)^{2}/4}}{1 + y^{2}}dy\, dx = \int\frac{dy}{1 + y^{2}} \cdot \frac{\xi}{2\sqrt{\pi}}\int e^{- \xi^{2}s^{2}/4}ds = \pi \cdot 1`,
independent of :math:`\xi` (Fubini). Hence
:math:`I_{\infty} = \int\sigma_{\gamma}\frac{dE}{E} \approx \frac{\sigma_{0}\Gamma_{\gamma}}{\Gamma E_{0}}\int\psi\, dE = \frac{\sigma_{0}\Gamma_{\gamma}}{\Gamma E_{0}}\frac{\Gamma}{2}\pi = \frac{\pi\sigma_{0}\Gamma_{\gamma}}{2E_{0}} = 128.5`
b, against 128.34 b computed over 4–50 eV (the 0.1% difference is the
part of the Lorentzian tail outside the window and the
:math:`\sqrt{E_{0}/E}` factor).

**4.3 Practical width.**
:math:`\Gamma_{p} = \Gamma\sqrt{\sigma_{0}/\sigma_{b}}`: for
:math:`\sigma_{b} = 20.6` b, :math:`\Gamma_{p} = 0.83` eV; for
:math:`\sigma_{b} = 1010.6` b, :math:`\Gamma_{p} = 0.119` eV. The energy
lost in a collision with U-238 is up to
:math:`\left( 1 - \alpha_{U} \right)E_{0} = 0.111` eV, with hydrogen up
to :math:`E_{0} = 6.7` eV. At low dilution :math:`\Gamma_{p} \gg 0.111`
eV: the absorber is “infinitely heavy” on the scale of the resonance —
**WR**. At :math:`\sigma_{d} = 1000` b, :math:`\Gamma_{p} \approx 0.12`
eV is comparable with the U-238 energy loss: neither limit is exact, and
indeed NR and WR bracket the reference in Table 4.1 (0.96865 and 0.96774
against 0.96787). For both, hydrogen scattering is “narrow”
(:math:`\Gamma_{p} \ll 6.7` eV).

**4.4 Why MC and the deterministic solution must agree.** Both solve Eq.
(4.1) exactly for the same cross-section table — Monte Carlo by
sampling, the recurrence (4.7) by quadrature converged to
:math:`10^{- 6}`; NR and WR change the equation. To resolve a difference
of 0.0002 at :math:`3\sigma` with :math:`p = 0.779`:
:math:`\sigma = 6.7 \times 10^{- 5} = \sqrt{p(1 - p)/N}`, so
:math:`N \approx 3.9 \times 10^{7}` histories.

**4.5 Doppler coefficient.**
:math:`\frac{1}{p}\frac{\Delta p}{\Delta T} = \frac{0.90676 - 0.91537}{0.91537 \times 700\ K} = - 1.34 \times 10^{- 5}`
K\ :math:`^{- 1}` at :math:`\sigma_{d} = 100` b: negative, as required
for a stable reactor; real fuel adds hundreds of resonances, giving the
familiar few pcm/K.

Chapter 5
---------

**5.1 Wielandt dominance ratio.** :math:`1/k_{0} = 0.445817`,
:math:`1/k_{1} = 1/\left( 0.976k_{0} \right) = 0.456780`,
:math:`1/k_{e} = 1/\left( k_{0} + 0.05 \right) = 0.436097`:
:math:`{DR}_{W} = (0.445817 - 0.436097)/(0.456780 - 0.436097) = 0.470`.
A factor :math:`10^{- 10}` needs
:math:`\ln 10^{- 10}/ln0.470 \approx 30` iterations — Table 5.1 shows 28
(the shift tightens as :math:`k^{(n)}` converges). Plain power
iteration: :math:`\ln 10^{- 10}/ln0.976 \approx 948`, against 585
measured, because the stopping test is on :math:`|\Delta k|`, and
:math:`k` — a ratio of integrals — converges faster than the source
shape (Section 1.1.4), so the test is met before the source error has
fallen by :math:`10^{- 10}`.

**5.2 GMRES properties.** With :math:`m = 1`,
:math:`\phi_{1} = \phi_{0} + y\, r_{0}` and the residual
:math:`r_{0} - yAr_{0}` is minimised over :math:`y`: the least-squares
solution of a one-dimensional problem. In general GMRES minimises over
:math:`\mathcal{K}_{m}`, i.e. over all polynomials :math:`p_{m}` with
:math:`p_{m}(0) = 1`:
:math:`\parallel r_{m} \parallel = min \parallel p_{m}(A)r_{0} \parallel`.
If :math:`A = I - K` is diagonalisable with :math:`d` distinct
eigenvalues :math:`\lambda_{i}`, the polynomial
:math:`p(z) = \prod_{i}^{}\left( 1 - z/\lambda_{i} \right)` of degree
:math:`d` annihilates :math:`r_{0}`, so (in exact arithmetic) GMRES
terminates in at most :math:`d` iterations.

**5.3 AR(1) autocorrelation time.** :math:`\rho(t) = \lambda^{t}`, so
:math:`\tau_{int} = \frac{1}{2} + \sum_{t \geq 1}^{}\lambda^{t} = \frac{1}{2} + \frac{\lambda}{1 - \lambda} = \frac{1 + \lambda}{2(1 - \lambda)}`.
Blocks of length :math:`B \gg \tau_{int}` are nearly independent, and
the blocked variance of the mean tends to :math:`2\tau_{int}Var/N`: the
plateau height relative to the naive error is
:math:`\sqrt{2\tau_{int}}`. At :math:`\delta = 1`,
:math:`\sqrt{2 \times 10.2} = 4.5`, matching
:math:`1.30 \times 10^{- 3}/2.9 \times 10^{- 4}`.

**5.4 DSA iteration count independent of** :math:`c`\ **.** By Eq.
(2.10) :math:`\rho_{DSA} \leq 0.2247c < 0.23` for all :math:`c \leq 1`,
so the error falls by at least a factor 4.4 per iteration;
:math:`10^{- 8}` needs at most :math:`\ln 10^{- 8}/ln0.23 \approx 13`
iterations whatever :math:`c` — 10 measured, because the finite slab
damps the worst Fourier modes.

Chapter 6
---------

**6.1 Truncation errors.** With :math:`r = \tau/\mu`:
:math:`e^{- r} = 1 - r + \frac{r^{2}}{2} - \frac{r^{3}}{6} + \ldots`;
the step scheme :math:`\frac{1}{1 + r} = 1 - r + r^{2} - r^{3} + \ldots`
differs by :math:`\frac{r^{2}}{2}`; diamond
:math:`\frac{1 - r/2}{1 + r/2} = 1 - r + \frac{r^{2}}{2} - \frac{r^{3}}{4} + \ldots`
differs by :math:`\frac{r^{3}}{12}`. Over :math:`T/\tau` cells the local
errors accumulate to :math:`O(r)` and :math:`O\left( r^{2} \right)`:
global orders 1 and 2 (stability lets the errors add rather than
multiply).

**6.2 Bernoulli diagnostics.** With score 1 with probability :math:`p`:
:math:`R^{2} = \frac{1 - p}{Np} \approx \frac{1}{Np}` and
:math:`VOV \approx \frac{1}{Np}`. For :math:`p = e^{- 10}`,
:math:`N = 2000`: :math:`Np = 0.091`, :math:`R \approx 3.3`,
:math:`VOV \approx 11` — the *expected* values. In Table 6.2 the means
are taken over replicas that actually scored (mostly exactly one score),
for which :math:`R \approx 1` and :math:`VOV \approx 1`: the diagnostics
are themselves biased when the event is that rare, but both are still
ten times the acceptance limit of 0.1.

**6.3 GCI for diffusion.** With 80, 160, 320 cells:
:math:`k = 0.90723218`, :math:`0.90722400`, :math:`0.90722196`;
:math:`p = 2.000`,
:math:`GCI = 1.25 \times \left| k_{320} - k_{160} \right|/k_{320}/\left( 2^{2} - 1 \right) = 9.4 \times 10^{- 7}`,
i.e. a band of :math:`\pm 8.5 \times 10^{- 7}` in :math:`k`. The exact
diffusion eigenvalue 0.90722127 differs from :math:`k_{320}` by
:math:`6.8 \times 10^{- 7}`: inside the band. (The transport value 1.0
is of course far outside: GCI measures discretisation error only.)

**6.4 Sampling error of a coverage frequency.** A frequency estimated
from 1000 independent replicas with true value 0.683 has standard
deviation :math:`\sqrt{0.683 \times 0.317/1000} = 0.0147`; the observed
0.660–0.690 lie within :math:`1.6\sigma` of 0.683. Coverage of 0.096 is
:math:`40\sigma` away: a genuine failure.

Chapter 7
---------

**7.1 Code comparison table.** The table has 15 rows :math:`(R,\theta)`
and columns: MCNP F4 (He-3 rate), MCNP F25 (point flux), OpenMC (cell
flux and (n,p)), Geant4 (track-length flux), MAVRIC (point detector).
Discrepancies above :math:`3\sigma` are expected from (i) different
libraries or missing :math:`S(\alpha,\beta)` (thermal response), (ii)
point versus volume detectors near the block (25 cm detectors are only
5–10 cm from the surface), (iii) the Geant4 reaction count, which
includes all ``neutronInelastic`` channels of He-3 (to be checked
against the (n,p) channel only), (iv) MAVRIC’s multigroup data
(v7-200n47g) against continuous energy.

**7.2 Count rate.** Count rate :math:`= S \times m \times R_{np}`, where
:math:`S` is the specific neutron emission rate of Cf-252 (about
:math:`2.3 \times 10^{6}` s\ :math:`^{- 1}`\ µg\ :math:`^{- 1}`
[VERIFY]), :math:`m = 10` µg, and :math:`R_{np}` the computed reactions
per source neutron in one detector. For 1% statistics, :math:`10^{4}`
counts are needed, i.e. :math:`t = 10^{4}/\left( SmR_{np} \right)`; for
an *assumed* :math:`R_{np} = 10^{- 6}` (replace it by the computed
value) this is
:math:`10^{4}/\left( 2.3 \times 10^{6} \times 10 \times 10^{- 6} \right) \approx 435`
s, about 7 minutes.

**7.3 Symmetry.** In Problem B the geometry (a sphere at the origin) and
the source are invariant under rotation, so the flux depends only on
:math:`R`; a statistically significant angular variation means a
geometry, source-sampling or tally error. Problem A has no rotational
symmetry: the lead slab and the cube corners make the flux depend on
:math:`\theta`.

**7.4** :math:`k_{1}` **versus** :math:`k_{eff}`\ **.** Expanding the
uniform Watt source in eigenfunctions, Eq. (1.5), the first generation
produces :math:`k_{0}a_{0}S_{0} + \sum k_{n}a_{n}S_{n}` fission
neutrons; the ratio to the source is a weighted mean of
:math:`k_{0},k_{1},\ldots`, not :math:`k_{0}`. Iterating — storing the
fission sites of generation :math:`g` as the source of :math:`g + 1`
(e.g. by writing them to a file at ``EndOfEventAction`` and reading them
in ``GeneratePrimaries``), with renormalisation and inactive generations
— reproduces the power iteration of Chapter 1 and converges to
:math:`k_{eff}`.

**7.5 AmBe source in OpenMC.** Replace ``stats.Watt`` by
``stats.Tabular(energies_eV, probabilities, interpolation='histogram')``
from an evaluated AmBe spectrum (ISO 8529); keep ``stats.Point`` and
``stats.Isotropic``; renormalise the per-source results with the AmBe
emission rate; note that AmBe also emits 4.4 MeV gamma rays (enable
photon transport if the detector is gamma-sensitive) and that the source
capsule (steel) should be modelled.