---
title: "Monte Carlo and Deterministic Methods — Exercise Set with Full Solutions"
---

# About this exercise set

This exercise set complements the worked solutions of Appendix A with a second set of exercises, full solutions and four short programs. Every numerical answer was recomputed with the course codes; where the original solution needed a correction, the corrected text is marked **Verified correction**. References to sections, tables and equations point to the lecture notes of this site. The four programs of Section 3 are short enough to memorise: each follows a four-word hook, and the same words appear as comments in the code.

# Exercises

## Chapter 1 — Monte Carlo

**E1.1** Derive the sampling rules $r = R\xi^{1/3}$ (uniform point in a sphere), $s = - \ln\xi/\Sigma_{t}$ (flight distance), and the rule for a direction uniform on the unit sphere.

**E1.2** The analog transmission score of a pure absorber is Bernoulli with $p = e^{- T}$. Find the relative error after $N$ histories, and the number of histories for 1% relative error at $T = 2$, 5 and 10 mean free paths.

**E1.3** Prove that implicit capture with Russian roulette is unbiased. Why does it change nothing for a pure absorber?

**E1.4** (a) For $\psi = e^{- \alpha r}$, derive $E_{L}$ and $E(\alpha)$ and show the variance vanishes at $\alpha = 1$. (b) Repeat the variational calculation with $\psi = e^{- \beta r^{2}}$.

**E1.5** Estimate, with one-group diffusion theory, the dominance ratio of a PUb slab of half-thickness 60 cm, and the generations needed to damp the first harmonic of the source by $10^{- 3}$.

**E1.6** How many modular multiplications does skip-ahead by $k = 10^{12}$ steps need?

**E1.7** For $X_{n + 1} = \lambda X_{n} + \epsilon_{n}$ (independent noise), show $\tau_{int} = \frac{1}{2}\frac{1 + \lambda}{1 - \lambda}$ and relate it to the blocking plateau.

**E1.8** For a multiplicity distribution $p_{\nu}$ with generating function $G(z)$, express $\bar{\nu}$, $\operatorname{Var}(\nu)$ and the Diven factor $\overline{\nu(\nu - 1)}/{\bar{\nu}}^{2}$.

**E1.9** (course code) With `mc_keff`, the error of $k$ for $N = 20\, 000$ per generation and 500 active generations is $3.6 \times 10^{- 4}$. Predict the error for $N = 5000$ and 200 active generations, and state the assumption.

## Chapter 2 — Deterministic methods

**E2.1** Show that the Marshak condition $\phi/2 + D\phi\prime = 0$ means zero incoming partial current.

**E2.2** From the generating function (2.1), show $P_{l}(1) = 1$, $P_{l}( - \mu) = ( - 1)^{l}P_{l}(\mu)$, and derive the three-term recurrence.

**E2.3** Derive the diamond-difference transmission factor of a source-free cell, show it is the (1,1) Padé approximant of $e^{- \tau/\mu}$, and find when it is negative.

**E2.4** Derive the source-iteration eigenvalue $\omega_{SI} = c\arctan\lambda/\lambda$. How many iterations reduce an error by $10^{- 8}$ when $c = 0.999$?

**E2.5** Solve Case’s equation $1 = c\nu_{0}\tanh^{- 1}\left( 1/\nu_{0} \right)$ for $c = 0.8$ and compare $1/\nu_{0}$ with diffusion theory.

**E2.6** For the 100 cm slab ($k_{0} = 2.24307$, DR 0.976) compute the Wielandt dominance ratio with $k_{e} = k_{0} + 0.05$ and the iterations for $10^{- 10}$.

**E2.7** Compute the practical width of the 6.67 eV resonance for the dilutions $\sigma_{d} = 10$ b and 1000 b ($\sigma_{b} = \sigma_{d} + \sigma_{p}$, $\sigma_{p} = 10.6$ b) and decide between NR and WR.

**E2.8** From Table 4.1, compute the Doppler coefficient $\frac{1}{p}\frac{dp}{dT}$ at $\sigma_{d} = 100$ b, and explain its sign.

**E2.9** (course code) `sn_slab.py keff 2.872934 16 200 gl Ua` and `... dgl Ua` give different $k$. Which is more accurate, and why?

## Chapters 3 and 4 — production codes and comparison

**E3.1** Write the commands to: (a) build and run a Geant4 application with a macro; (b) run MCNP with 8 threads, plot its geometry, and continue an interrupted run; (c) install OpenMC and point it to its data; (d) run a SCALE input.

**E3.2** Follow one neutron of Problem A through Geant4’s run → event → track → step loop. Where does your code score?

**E3.3** Why must the five detectors at one radius agree in Godiva but not in Problem A?

**E3.4** Explain why Geant4’s “fission neutrons per source neutron” for Godiva is not $k_{eff}$, and how to obtain $k_{eff}$.

**E3.5** An OpenMC user gives the Watt parameters in MeV. What happens?

**E4.1** A spent-fuel cask: 3-D, 32 assemblies, detector 2 m outside 30 cm of steel. Choose a method and justify it.

# Full solutions

## Solutions, Chapter 1 — Monte Carlo

**S1.1 — Sampling by inversion.** If $F$ is the cumulative distribution, $F(x) = \xi$ gives $x$ with density $F\prime$.

-   *Sphere:* the fraction of volume inside $r$ is $F(r) = r^{3}/R^{3}$. Setting $r^{3}/R^{3} = \xi$ gives $r = R\xi^{1/3}$.
-   *Flight:* the probability of no collision over $s$ is $e^{- \Sigma_{t}s}$, so $F(s) = 1 - e^{- \Sigma_{t}s} = \xi\prime$ and $s = - \ln(1 - \xi\prime)/\Sigma_{t}$. Since $1 - \xi\prime$ is also uniform on (0,1), $s = - \ln\xi/\Sigma_{t}$.
-   *Direction:* area on the unit sphere is $d\mu\, d\varphi$, uniform in $\mu \in \lbrack - 1,1\rbrack$ and $\varphi \in \lbrack 0,2\pi)$. So $\mu = 2\xi_{1} - 1$, $\varphi = 2\pi\xi_{2}$, $\Omega = \left( \sqrt{1 - \mu^{2}}\cos\varphi,\sqrt{1 - \mu^{2}}\sin\varphi,\mu \right)$.

**S1.2 — Error of a Bernoulli score.** Each history scores 1 with probability $p$, else 0. Mean $p$, variance $p(1 - p)$, so

$$\sigma_{\bar{p}} = \sqrt{\frac{p(1 - p)}{N}},\quad\quad R = \frac{\sigma_{\bar{p}}}{p} = \sqrt{\frac{1 - p}{Np}},\quad\quad N = \frac{1 - p}{pR^{2}}.$$

With $R = 0.01$: $T = 2$, $p = 0.1353$: $N = 6.4 \times 10^{4}$. $T = 5$, $p = 6.74 \times 10^{- 3}$: $N = 1.5 \times 10^{6}$. $T = 10$, $p = 4.54 \times 10^{- 5}$: $N = 2.2 \times 10^{8}$. Each extra mean free path multiplies the cost by $e \approx 2.7$: the deep-penetration problem.

**S1.3 — Implicit capture is unbiased.** *Collision:* analog play keeps weight $w$ with probability $c$ and 0 otherwise, so the expected outgoing weight is $cw$. Implicit capture always continues with weight $cw$ — the same expectation. *Roulette:* a particle of weight $w < w_{low}$ survives with probability $w/w_{s}$ at weight $w_{s}$, so the expected weight is $w_{s} \cdot w/w_{s} = w$. Every tally is a sum of weights times scores, so its expectation is unchanged at every step: unbiased. The variance falls because the absorption coin-flip is removed. *Pure absorber:* $c = 0$, so the weight becomes 0 at the first collision — exactly analog capture. Nothing changes and the FOM is the same.

**S1.4 — Variational Monte Carlo.** (a) For a function of $r$, $\nabla^{2}f = \frac{1}{r^{2}}\frac{d}{dr}\left( r^{2}f\prime \right)$. With $f = e^{- \alpha r}$: $\nabla^{2}f = \left( \alpha^{2} - 2\alpha/r \right)f$. Then

$$E_{L} = \frac{- \frac{1}{2}\nabla^{2}\psi - \psi/r}{\psi} = - \frac{\alpha^{2}}{2} + \frac{\alpha}{r} - \frac{1}{r} = - \frac{\alpha^{2}}{2} + \frac{\alpha - 1}{r}.$$

Under $|\psi|^{2} \propto e^{- 2\alpha r}$: $\langle 1/r\rangle = \frac{\int_{0}^{\infty}re^{- 2\alpha r}dr}{\int_{0}^{\infty}r^{2}e^{- 2\alpha r}dr} = \frac{1/(2\alpha)^{2}}{2/(2\alpha)^{3}} = \alpha$. Hence $E(\alpha) = - \frac{\alpha^{2}}{2} + (\alpha - 1)\alpha = \frac{\alpha^{2}}{2} - \alpha$, minimum $- \frac{1}{2}$ at $\alpha = 1$. At $\alpha = 1$, $E_{L} = - \frac{1}{2}$ for every $r$: zero variance, because $\psi$ is then the exact eigenfunction. (b) For $\psi = e^{- \beta r^{2}}$: $\langle T\rangle = \frac{3\beta}{2}$, $\langle 1/r\rangle = 2\sqrt{2\beta/\pi}$, so $E(\beta) = \frac{3\beta}{2} - 2\sqrt{\frac{2\beta}{\pi}}$. Setting $dE/d\beta = \frac{3}{2} - \sqrt{\frac{2}{\pi\beta}} = 0$ gives $\beta = \frac{8}{9\pi} = 0.2829$ and $E = - \frac{4}{3\pi} = - 0.4244$ hartree, 15% above $- 0.5$. A Gaussian has the wrong cusp at $r = 0$ and the wrong tail.

**S1.5 — Dominance ratio.** $\Sigma_{t} = 0.3264$, $\Sigma_{a} = 0.1012$ cm⁻¹; $D = 1/3\Sigma_{t} = 1.021$ cm; $L^{2} = D/\Sigma_{a} = 10.09$ cm². With extrapolated half-width $\widetilde{a} = a + 2D = 62.04$ cm: $B_{0} = \pi/2\widetilde{a} = 0.0253$ cm⁻¹, $L^{2}B_{0}^{2} = 0.00647$. The next symmetric mode has $B_{1} = 3B_{0}$, so

$$DR = \frac{k_{1}}{k_{0}} = \frac{1 + L^{2}B_{0}^{2}}{1 + 9L^{2}B_{0}^{2}} = \frac{1.00647}{1.05823} = 0.951.$$

Generations: $g = \ln 10^{- 3}/\ln 0.951 \approx 138$. **Verified correction:** this is the dominance ratio among the modes *symmetric* about the mid-plane, the only ones a symmetric starting source excites. The antisymmetric mode $\sin(2B_0x)$ has $DR = (1+L^2B_0^2)/(1+4L^2B_0^2) = 0.981$; it is fed by the statistical noise and governs the generation-to-generation correlation. The Shannon-entropy figure (Section 1.7) flattens after about 100 generations, consistent with this estimate.

**S1.6 — Skip-ahead cost.** $g^{k}$ is built from the squares $g,g^{2},g^{4},\ldots$, one squaring per binary digit of $k$ ($\lceil\log_{2}k\rceil = 40$ for $k = 10^{12}$), and one multiplication for each 1-bit: $10^{12}$ has 13 of them. With the final multiplication by $x_{n}$: $40 + 13 + 1 =$ **54** modular multiplications, instead of $10^{12}$ steps.

**S1.7 — Autocorrelation time.** Stationarity gives $\operatorname{Var}X = \lambda^{2}\operatorname{Var}X + \sigma_{\epsilon}^{2}$ and $\operatorname{Cov}\left( X_{n},X_{n + t} \right) = \lambda^{t}\operatorname{Var}X$, so $\rho(t) = \lambda^{t}$. Then

$$\tau_{int} = \frac{1}{2} + \sum_{t \geq 1}^{}\lambda^{t} = \frac{1}{2} + \frac{\lambda}{1 - \lambda} = \frac{1}{2}\,\frac{1 + \lambda}{1 - \lambda}.$$

The true variance of the mean is $2\tau_{int}\operatorname{Var}X/N$, so the blocking plateau is $\sqrt{2\tau_{int}}$ times the naive error. Example: $\lambda = 0.9$ gives $\tau_{int} = 9.5$, so the naive error is $\sqrt{19} = 4.4$ times too small.

**S1.8 — Multiplicity generating function.** $G(z) = \sum_{\nu}^{}p_{\nu}z^{\nu}$, so $G(1) = 1$, $G\prime(1) = \sum\nu p_{\nu} = \bar{\nu}$ and $G''(1) = \sum\nu(\nu - 1)p_{\nu} = \overline{\nu(\nu - 1)}$. Hence $\operatorname{Var}(\nu) = G''(1) + G\prime(1) - G\prime(1)^{2}$ and the Diven factor is $D = G''(1)/G\prime(1)^{2}$.

**S1.9 — Scaling of the error.** If generations are independent, $\sigma_{k} \propto 1/\sqrt{N\, n_{act}}$:

$$\sigma = 3.6 \times 10^{- 4}\sqrt{\frac{20\, 000 \times 500}{5000 \times 200}} = 3.6 \times 10^{- 4} \times \sqrt{10} = 1.1 \times 10^{- 3}.$$

The assumption is that generations are uncorrelated. That is nearly true for the global $k$, but false for local tallies in a high-DR system (Chapter 5).

## Solutions, Chapter 2 — Deterministic methods

**S2.1 — Marshak condition.** In the $P_{1}$ approximation, $\psi = \frac{1}{4\pi}(\phi + 3\mu J)$. The incoming current at the right face is

$$J^{-} = \int_{\mu < 0}^{}|\mu|\psi\, d\Omega = \frac{2\pi}{4\pi}\int_{- 1}^{0}( - \mu)(\phi + 3\mu J)\, d\mu = \frac{\phi}{4} - \frac{J}{2}.$$

With Fick’s law $J = - D\phi\prime$: $J^{-} = 0 \Leftrightarrow \frac{\phi}{4} + \frac{D\phi\prime}{2} = 0 \Leftrightarrow \frac{\phi}{2} + D\phi\prime = 0$.

**S2.2 — Legendre polynomials from the generating function.** Let $g(\mu,t) = \left( 1 - 2\mu t + t^{2} \right)^{- 1/2} = \sum_{l}^{}P_{l}(\mu)t^{l}$.

* $\mu = 1$: $g = (1 - t)^{- 1} = \sum t^{l}$, so $P_{l}(1) = 1$.
* $g( - \mu, - t) = g(\mu,t)$, so $\sum P_{l}( - \mu)( - t)^{l} = \sum P_{l}(\mu)t^{l}$, i.e. $P_{l}( - \mu) = ( - 1)^{l}P_{l}(\mu)$.
* $\partial_{t}g = (\mu - t)\left( 1 - 2\mu t + t^{2} \right)^{- 3/2}$, so $\left( 1 - 2\mu t + t^{2} \right)\partial_{t}g = (\mu - t)g$. Insert the series and collect $t^{l}$: $(l + 1)P_{l + 1} - 2\mu lP_{l} + (l - 1)P_{l - 1} = \mu P_{l} - P_{l - 1}$, i.e. $(l + 1)P_{l + 1} = (2l + 1)\mu P_{l} - lP_{l - 1}$.

**S2.3 — Diamond difference.** With $q = 0$, the cell balance is $\mu\left( \psi_{+} - \psi_{-} \right) + \Sigma_{t}\Delta\,\psi_{c} = 0$, and the closure is $\psi_{c} = \frac{1}{2}\left( \psi_{+} + \psi_{-} \right)$. With $x = \tau/\mu$, $\tau = \Sigma_{t}\Delta$:

$$\psi_{+} - \psi_{-} + \frac{x}{2}\left( \psi_{+} + \psi_{-} \right) = 0\  \Rightarrow \ \frac{\psi_{+}}{\psi_{-}} = \frac{1 - x/2}{1 + x/2}.$$

The exact factor is $e^{- x} = 1 - x + \frac{x^{2}}{2} - \frac{x^{3}}{6} + \ldots$, and $\frac{1 - x/2}{1 + x/2} = 1 - x + \frac{x^{2}}{2} - \frac{x^{3}}{4} + \ldots$: equal through $x^{2}$, the (1,1) Padé approximant. The error per cell is $x^{3}/12$, which gives second order overall. The factor is negative for $x > 2$, i.e. $\tau > 2\mu$. Grazing directions (small $\mu$) are the first to fail.

**S2.4 — Source iteration.** Put an error $\epsilon(x) = e^{i\lambda\Sigma_{t}x}$ in the scalar flux. The sweep solves $\mu\psi\prime + \Sigma_{t}\psi = \frac{c\Sigma_{t}}{2}e^{i\lambda\Sigma_{t}x}$, whose bounded solution is $\psi = \frac{c}{2}\frac{e^{i\lambda\Sigma_{t}x}}{1 + i\lambda\mu}$. The new scalar error is

$$\omega = \frac{c}{2}\int_{- 1}^{1}\frac{d\mu}{1 + i\lambda\mu} = \frac{c}{2}\int_{- 1}^{1}\frac{1 - i\lambda\mu}{1 + \lambda^{2}\mu^{2}}d\mu = c\int_{0}^{1}\frac{d\mu}{1 + \lambda^{2}\mu^{2}} = c\,\frac{\arctan\lambda}{\lambda}$$

(the odd imaginary part integrates to 0). Since $\arctan\lambda/\lambda \rightarrow 1$ as $\lambda \rightarrow 0$, $\rho = c$. Iterations: $n = \ln 10^{- 8}/\ln 0.999 = 18\, 400$. We measured 9005 *sweeps* to a step of $10^{- 8}$ (Table 5.2), which stops early — false convergence: the remaining error is about $\delta\rho/(1-\rho)$, and indeed $\phi_{mid}$ differs from the GMRES result in the sixth digit.

**S2.5 — Case’s discrete eigenvalue.** Solve $f\left( \nu_{0} \right) = 0.8\,\nu_{0}\tanh^{- 1}\left( 1/\nu_{0} \right) - 1 = 0$ by bisection on $(1,50)$: $\nu_{0} = 1.4076$, $1/\nu_{0} = 0.7104$. Diffusion: $\sqrt{3(1 - c)} = \sqrt{0.6} = 0.7746$, 9% too large. Expanding $\tanh^{- 1}(1/\nu) = 1/\nu + 1/3\nu^{3} + \ldots$ gives $1 \approx c\left( 1 + 1/3\nu_{0}^{2} \right)$, i.e. $1/\nu_{0}^{2} \approx 3(1 - c)/c$. This agrees with diffusion as $c \rightarrow 1$, and only then.

**S2.6 — Wielandt shift.** $1/k_{0} = 0.44582$, $1/k_{1} = 1/\left( 0.976k_{0} \right) = 0.45678$, $1/k_{e} = 1/2.29307 = 0.43610$.

$${DR}_{W} = \frac{1/k_{0} - 1/k_{e}}{1/k_{1} - 1/k_{e}} = \frac{0.00972}{0.02068} = 0.470.$$

Iterations for $10^{- 10}$: $\ln 10^{- 10}/\ln 0.470 = 31$; measured 28. Without the shift: $\ln 10^{- 10}/\ln 0.976 = 948$ for the full source error (the power iteration stopped on $|\Delta k|$ after 585). The shift costs a harder inner solve, because $A - F/k_{e}$ is nearly singular.

**S2.7 — Practical width.** $\Gamma_{p} = \Gamma\sqrt{\sigma_{0}/\sigma_{b}}$, with $\sigma_{0} = 23\, 742$ b and $\Gamma = 24.48$ meV: $\Gamma_{p} = 0.83$ eV at $\sigma_{d} = 10$ b ($\sigma_{b} = 20.6$ b) and 0.119 eV at $\sigma_{d} = 1000$ b ($\sigma_{b} = 1010.6$ b). (**Verified correction:** the original used $\sigma_{b} = 10$ b, which is below the potential scattering of U-238 alone; the conclusion is unchanged.) The largest energy loss per collision is $(1 - \alpha)E_{0}$: U-238 ($\alpha = 0.9833$) 0.111 eV; H ($\alpha = 0$) 6.67 eV. At low dilution $\Gamma_{p} \gg 0.111$ eV, so collisions with U do not leave the resonance: **WR** for the absorber (NR for hydrogen, which is included in both). At high dilution $\Gamma_{p} \approx 0.11$ eV, both approximations work. Table 4.1 confirms it: WR within 0.0002 everywhere, NR 0.079 low at 10 b ($p_{NR} = 0.6988$ against $p = 0.7777$).

**S2.8 — Doppler coefficient.**

$$\frac{1}{p}\frac{dp}{dT} \approx \frac{0.90676 - 0.91537}{0.91537 \times 700\ K} = - 1.3 \times 10^{- 5}\ K^{- 1}.$$

Heating broadens the resonance while keeping its area. The peak falls, so self-shielding weakens, absorption rises and $p$ falls. Hotter fuel gives lower reactivity: negative feedback, a prompt safety mechanism.

**S2.9 — Quadrature at a free surface.** `dgl` (double-Gauss) is more accurate. The angular flux at a vacuum boundary jumps at $\mu = 0$ (zero inward, finite outward). A full-range Gauss rule integrates a function with a jump only algebraically ($N^{- 2.1}$ measured). Gauss on each half-range integrates each smooth half exactly, so the leakage is right. **Verified values** (`sn_slab.py keff 2.872934 N 200 … Ua`): Gauss–Legendre $k = 0.996149$ ($S_8$), $0.999173$ ($S_{16}$), $0.999802$ ($S_{32}$); double-Gauss $0.999954$ ($S_8$, error $4.6\times10^{-5}$) and $0.9999993$ ($S_{16}$, $7\times10^{-7}$), after which the 200-cell spatial error ($\sim10^{-6}$) dominates. (**Verified correction:** the original stated $5\times10^{-7}$ already at $S_8$; that level is reached at $S_{16}$.)

## Solutions, Chapters 3 and 4 — production codes and comparison

**S3.1 — Commands.**

    (a) mkdir build && cd build && cmake .. && make -j4 && ./nsrc runA.mac
    (b) mcnp6 i=deck tasks 8       mcnp6 ip i=deck        mcnp6 c runtpe=runtpe
    (c) conda create -n openmc-env -c conda-forge openmc ; conda activate openmc-env
        export OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml
    (d) scalerte godiva_csas6.inp          (output: godiva_csas6.out)

**S3.2 — One Geant4 event.** `/run/beamOn N` starts the run (`RunAction::BeginOfRunAction`). Event $i$: `GeneratePrimaries` creates a neutron at the origin with a Watt energy and an isotropic direction, and puts it on the stack as a track. Each step, the elastic, inelastic, capture and fission processes propose distances; the shortest wins, or the volume boundary does. The neutron moves, the winning process acts, and any secondaries (gammas, protons) go on the stack. After every step, `SteppingAction::UserSteppingAction` runs: **this is where we score** — if the step lies in a He-3 sphere, its length is added to that detector’s track-length sum. The track ends when the neutron is captured or leaves the world; the event ends when the stack is empty. `EndOfRunAction` divides by $V_{i}N$ and writes the CSV file.

**S3.3 — Symmetry test.** Godiva is a sphere in vacuum with a spherically symmetric fission source, so the flux depends only on $R$: the five angles must agree within statistics. A significant difference means an error in geometry, source or tally — a free check. Problem A is not symmetric: lead covers $+ x$ (θ = 0°), and the cube corners give 45° and 135° longer hydrogen paths.

**S3.4 — Not** $k_{eff}$**.** By Eq. (1.5) the first generation from an assumed source gives $k_{1} = \sum_{n}^{}a_{n}k_{n}/\sum a_{n}$, a mixture of modes weighted by how the start source projects on them. Only after the higher modes decay is the ratio $k_{0}$. To obtain $k_{eff}$: bank the fission sites of each generation, use them as the next source, discard the first generations (until the entropy is flat), and average the rest — or use MCNP `KCODE`, OpenMC or KENO.

**S3.5 — Units.** OpenMC works in eV, so $a = 1.025$ is read as 1.025 eV instead of $1.025 \times 10^{6}$ eV. The source is born almost thermal. The input is valid, so the code runs and gives plausible-looking but wrong detector responses. Always plot the source spectrum and compare its mean with $3a/2 + a^{2}b/4 = 2.31$ MeV.

**S4.1 — Spent-fuel cask.** Deterministic $S_{N}$ would need a fine 3-D mesh of 32 assemblies and the steel, with hundreds of groups and directions ($> 10^{11}$ unknowns), and would show ray effects towards a small detector. Analog Monte Carlo has the geometry right, but the detector is behind about 15 mean free paths, so its FOM is hopeless (the deep-penetration cost of E1.2: $N$ grows like $e^{T}$). The answer is **hybrid**: a coarse deterministic adjoint for the detector builds the importance map (CADIS), then Monte Carlo runs with weight windows — SCALE/MAVRIC, or MCNP with ADVANTG weight windows.

# Four short programs to remember

Each program fits on one screen and follows a four-word hook. The Python and Fortran versions do the same steps in the same order. The full course codes (Chapters 1 and 2, Appendix C) add the portable generator, tallies, DSA, other geometries and the remaining studies.

| **Program**                                  | **Hook**                       | **Python**                | **Fortran**               | **Exact**          |
|---------------|---------------|---------------|---------------|---------------|
| `mc_k` — Monte Carlo $k$, Ua slab            | FLY – HIT – CHOOSE – SCORE     | 1.00332 ± 0.00171         | 0.99780 ± 0.00169         | 1                  |
| `vmc_h` — VMC hydrogen, $\alpha = 0.8,1,1.2$ | STEP – TEST – ACCEPT – AVERAGE | −0.4802, −0.5000, −0.4821 | −0.4765, −0.5000, −0.4808 | −0.48, −0.5, −0.48 |
| `sn_k` — $S_{16}$ double-Gauss, 200 cells    | SOURCE – SWEEP – SUM – UPDATE  | 0.9999993                 | 0.9999993                 | 1                  |
| `fd_h` — FD hydrogen, $h = 0.03$             | GRID – MATRIX – SOLVE – CHECK  | −0.499888, −0.124993      | −0.499888, −0.124993      | −0.5, −0.125       |

The Monte Carlo results differ between the languages because each uses its own built-in random generator; both lie within 2σ of the exact value (VMC errors ≈ 0.002). The deterministic results agree to every digit. Run: `python3 mc_k.py`, or `gfortran -O2 mc_k.f90 -o mc_k && ./mc_k`.

## `mc_k` — Monte Carlo $k$ of a bare Ua slab: FLY – HIT – CHOOSE – SCORE

{{CODE:python:../lecture_codes/code/mini/mc_k.py}}

{{CODE:fortran:../lecture_codes/code/mini/mc_k.f90}}

## `vmc_h` — Variational Monte Carlo for hydrogen: STEP – TEST – ACCEPT – AVERAGE

{{CODE:python:../lecture_codes/code/mini/vmc_h.py}}

{{CODE:fortran:../lecture_codes/code/mini/vmc_h.f90}}

## `sn_k` — $S_{16}$ double-Gauss $k$-eigenvalue: SOURCE – SWEEP – SUM – UPDATE

{{CODE:python:../lecture_codes/code/mini/sn_k.py}}

{{CODE:fortran:../lecture_codes/code/mini/sn_k.f90}}

## `fd_h` — Hydrogen by finite differences: GRID – MATRIX – SOLVE – CHECK

{{CODE:python:../lecture_codes/code/mini/fd_h.py}}

{{CODE:fortran:../lecture_codes/code/mini/fd_h.f90}}

