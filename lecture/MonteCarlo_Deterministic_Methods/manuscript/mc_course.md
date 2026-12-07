---
title: "Monte Carlo and Deterministic Methods"
subtitle: "Neutron transport and the hydrogen atom — theory, Python 3 and Fortran 90 codes, verification, convergence and production codes"
---

# How to use these notes

These notes are written for PhD students who have met the Boltzmann transport equation and the Schrödinger equation before, but who have not yet *built* a transport solver and verified it. Part 0 is a short refresher; the two main chapters then follow one fixed pattern so that the two families of methods can be compared item by item:

| **Item** | **Content**                                                                                                                                              |
|------------------------------------|------------------------------------|
| \(a\)    | Theory and illustration, with numbered citations \[n\]                                                                                                   |
| \(b\)    | Analytical scheme / derivation                                                                                                                           |
| \(c\)    | Numerical scheme: algorithm and logic flowchart                                                                                                          |
| \(d\)    | Code in Python 3 **and** Fortran 90 — both run and cross-checked                                                                                         |
| \(e\)    | Verification: normalisation, comparison with exact / high-precision values                                                                               |
| \(f\)    | Normalisation, orthogonality, eigen-structure, generating functions, error analysis and convergence theory, with observed-versus-theoretical order plots |
| \(g\)    | Known faults and pitfalls, each with a demonstration                                                                                                     |
| \(h\)    | Exercises (worked solutions in Appendix A)                                                                                                               |

Chapters 3–6 then treat four topics that cut across both families, again with codes in both languages and the same (a)–(h) items: **recurrence relations** (Chapter 3), **resonance absorption and self-shielding** (Chapter 4), **recursive and iterative algorithms** — power iteration, Wielandt shift, GMRES, Markov chains (Chapter 5) — and **convergence theory** (Chapter 6). Chapter 7 models two classic problems — a **Cf-252 neutron source in a lead-shielded polyethylene block** and the **Godiva bare HEU sphere** — in OpenMC, MCNP6, Geant4 and SCALE, with fifteen detectors at five angles and three distances, and explains every card and function. Chapter 8 compares the deterministic and Monte Carlo families and answers the question *which is better, and when*.

**Reference values.** Every number quoted in Chapters 1, 2 and 4 was produced by the codes listed in Appendix C and was obtained by running both the Python and the Fortran version. The two Monte Carlo implementations share a portable random-number generator and reproduce each other *digit for digit*; the deterministic implementations agree to all printed digits. Results of the licensed codes (MCNP, SCALE) and of Geant4/OpenMC are **not** included: their inputs are provided for a licensed user to run, together with the results the inputs should reproduce (Section 7.6).

**Citations.** Numbered citations \[n\] refer to one master bibliography (end of the notes); each chapter ends with the subset it cites, with ISBN/DOI and section or equation numbers. Items that could not be checked against a primary source are marked **\[VERIFY\]**.

**Notation.** $\psi\left( \mathbf{r},\Omega,E \right)$ angular flux; $\phi = \int_{4\pi}^{}\psi\, d\Omega$ scalar flux; $\Sigma_{t},\Sigma_{s},\Sigma_{f},\Sigma_{c},\Sigma_{a}$ macroscopic total, scattering, fission, capture, absorption cross sections (cm$^{- 1}$); $\nu$ neutrons per fission; $c = \Sigma_{s}/\Sigma_{t}$ scattering ratio; $k$ multiplication eigenvalue; $\mu = \cos\theta$; $\xi$ a uniform random number on $(0,1)$; atomic units ($\hslash = m_{e} = e = 1$, energies in hartree, lengths in bohr) for hydrogen.

**One-group benchmark data** used throughout \[7, Tables 5 and 11\]:

| **Material** | $\nu$ | $\Sigma_{f}$ | $\Sigma_{c}$ | $\Sigma_{s}$ | $\Sigma_{t}$ | $k_{\infty}$ |
|-----------|-----------|-----------|-----------|-----------|-----------|-----------|
| PUb (Pu-239) | 2.84  | 0.081600     | 0.019584     | 0.225216     | 0.32640      | 2.2902       |
| Ua (U-235)   | 2.70  | 0.065280     | 0.013056     | 0.248064     | 0.32640      | 2.2500       |

| **Benchmark (Sood et al. \[7\])**             | **Geometry**              | **Critical dimension** $r_{c}$ **(cm)** | **Exact** $k$ |
|------------------|------------------|------------------|------------------|
| PUb-1-0-SL (problem 6)                        | bare slab, half-thickness | 2.256751                                | 1             |
| PUb-1-0-SP (problem 8)                        | bare sphere, radius       | 6.082547                                | 1             |
| Ua-1-0-SL (problem 12)                        | bare slab, half-thickness | 2.872934                                | 1             |
| Ua-1-0-SP (problem 14) — a *one-group Godiva* | bare sphere, radius       | 7.428998                                | 1             |

# Part 0 — Foundations in brief

> **In simple words.** Neutrons fly in straight lines, hit nuclei, scatter, get absorbed or cause fission. The *transport equation* is a book-keeping rule for all of that: what comes in minus what goes out. We can solve it in two ways — by **following many random neutrons** (Monte Carlo) or by **chopping space, angle and energy into small pieces and solving equations on them** (deterministic methods). The hydrogen atom is our second test problem, because its exact answers are known.

## 0.1 The linear Boltzmann transport equation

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

## 0.2 The two ways to solve it

|                      | **Deterministic**                                                                     | **Monte Carlo**                                                |
|------------------------|------------------------|------------------------|
| What is approximated | the *equation*: phase space is discretised (energy groups, angles, mesh)              | nothing in the equation; the *answer* is a sample mean         |
| Error                | discretisation (truncation) error, $O\left( h^{p} \right)$, $O\left( N^{- q} \right)$ | statistical, $\sigma \propto N^{- 1/2}$, plus data/model error |
| Output               | the whole solution $\psi$ everywhere                                                  | only the quantities that are tallied                           |
| Geometry             | mesh-bound                                                                            | exact (combinatorial / CSG)                                    |
| Typical failure      | ray effects, negative fluxes, false convergence                                       | undersampling, unconverged source, correlated errors           |

Both families need the same nuclear data; both need verification against problems with known answers. The one-group benchmarks of Sood, Forster and Parsons \[7\] give *exact* transport answers and are used throughout.

![What each family discretises: a deterministic method fixes a mesh and a set of directions; Monte Carlo samples positions and directions at random.](media/rId22.png){width=80%}

## 0.3 Minimal quantum mechanics: the hydrogen atom

The Schrödinger equation is an eigenvalue problem of the same mathematical type as the reactor $k$-problem: a self-adjoint operator, a discrete spectrum, orthogonal eigenfunctions. For hydrogen, separating $\psi_{nlm} = R_{nl}(r)Y_{l}^{m}(\theta,\varphi)$ and writing $u = rR$ gives the radial equation \[5, Sec. 4.2\] (atomic units)

$$- \frac{1}{2}u''(r) + \left\lbrack \frac{l(l + 1)}{2r^{2}} - \frac{1}{r} \right\rbrack u(r) = E\, u(r),\quad\quad u(0) = 0,\ u(\infty) = 0. \tag{0.4}$$

Its bound-state eigenvalues \[5, Eq. 4.70\] and normalised eigenfunctions are

$$E_{n} = - \frac{1}{2n^{2}}\ \text{hartree} = - \frac{13.6\ \text{eV}}{n^{2}},\quad\quad R_{nl}(r) = \sqrt{(\frac{2}{n})^{3}\frac{(n - l - 1)!}{2n\,(n + l)!}}\mspace{6mu} e^{- r/n}(\frac{2r}{n})^{l}L_{n - l - 1}^{(2l + 1)}\left( \frac{2r}{n} \right), \tag{0.5}$$

with $L_{m}^{(\alpha)}$ the generalised Laguerre polynomials in the modern convention (DLMF 18.3, 18.5.12 \[9\]). *Caution:* Griffiths’ first edition \[5, Eqs. 4.86–4.88, Table 4.5\] uses the older convention $L_{q - p}^{p}(x) = ( - 1)^{p}\, q!\, L_{q - p}^{(p)}(x)$, which changes the normalisation constant; mixing the two conventions is a classic source of wrong normalisation factors. Equation (0.5) has been checked numerically against our finite-difference eigenvectors (Section 2.5). Their **generating function** (DLMF 18.12.13 \[9\])

$$\sum_{m = 0}^{\infty}L_{m}^{(\alpha)}(x)\, z^{m} = (1 - z)^{- \alpha - 1}\exp\left( \frac{- xz}{1 - z} \right),\quad\quad|z| < 1, \tag{0.6}$$

delivers the three-term recurrence used in our codes (DLMF 18.9.13), the orthogonality $\int_{0}^{\infty}x^{\alpha}e^{- x}L_{m}^{(\alpha)}L_{m\prime}^{(\alpha)}dx = \Gamma(m + \alpha + 1)\delta_{mm\prime}/m!$ (DLMF 18.3) and hence the normalisation in (0.5). Orthonormality of the radial functions, $\int_{0}^{\infty}u_{nl}u_{n\prime l}\, dr = \delta_{nn\prime}$ \[5, Eq. 4.90\], is the test we impose on every numerical eigenvector in Chapters 1 and 2.

![The Coulomb potential, the effective potential for l=1 and the first four bound levels of hydrogen.](media/rId26.png){width=80%}

The hydrogen atom is used here as the *quantum* verification problem: Monte Carlo attacks it through the variational principle (Chapter 1) and deterministic methods through matrix eigenvalue problems (Chapter 2).

**Key points to remember.** (1) The transport equation is a balance: streaming + collisions = scattering + fission + source. (2) Fixed-source problems ask “how many neutrons arrive here?”; eigenvalue problems ask “is the system critical ($k = 1$)?”. (3) Monte Carlo approximates the *answer* by sampling; deterministic methods approximate the *equation* by discretising. (4) Hydrogen has exact eigenvalues $E_{n} = - 1/\left( 2n^{2} \right)$ and orthonormal eigenfunctions — a perfect check for any eigenvalue solver.

## References for Part 0

\[1\] Lewis & Miller, Secs. 1-5, 1-6, 5-2, 5-3. \[5\] Griffiths, Sec. 4.2, Eqs. 4.70, 4.86–4.88, 4.90, Table 4.5. \[7\] Sood, Forster & Parsons, Tables 5, 11. \[9\] NIST DLMF §§8.19, 18.3, 18.5, 18.9, 18.12. \[13\] Wagner & Haghighat. Full entries in the bibliography.

# Chapter 1 — Monte Carlo Methods

> **In simple words.** Monte Carlo is a *game of chance played by the computer*. We follow one neutron at a time: roll a random number to decide how far it flies, roll another to decide what happens when it hits a nucleus, and keep going until it is absorbed or escapes. Repeat a million times and average. The answer is never exact, but its error is known and shrinks like $1/\sqrt{N}$: four times more neutrons halve the error. The same idea, with a different “game”, finds the ground state of hydrogen.

## 1.1 (a) Theory and illustration

### 1.1.1 Monte Carlo as statistical estimation

A Monte Carlo calculation estimates an expectation. If $x$ is distributed with density $f(x)$ and $g$ is a score function, then

$$G = E\lbrack g\rbrack = \int g(x)f(x)\, dx \approx {\bar{G}}_{N} = \frac{1}{N}\sum_{i = 1}^{N}g\left( x_{i} \right),\quad\quad x_{i} \sim f. \tag{1.1}$$

${\bar{G}}_{N}$ is unbiased; by the law of large numbers it converges to $G$, and by the **central limit theorem** (CLT) \[2, Secs. 2.6–2.8\]

$$\sqrt{N}\,\left( {\bar{G}}_{N} - G \right)\ \overset{d}{\rightarrow}\ \mathcal{N}\left( 0,\sigma^{2} \right),\quad\quad\sigma^{2} = \operatorname{Var}\lbrack g\rbrack,\quad\quad s_{\bar{G}} = \frac{s}{\sqrt{N}}. \tag{1.2}$$

The error therefore falls as $N^{- 1/2}$ **in any dimension** — the reason Monte Carlo wins for the six-dimensional transport problem. The quality of a scheme is summarised by the **figure of merit** $FOM = 1/\left( R^{2}T \right)$, with $R = s_{\bar{G}}/\bar{G}$ the relative error and $T$ the computing time; since $R^{2} \propto 1/N \propto 1/T$, the FOM is constant for a given algorithm, and variance reduction aims to increase it \[1, Sec. 7-4\], \[4\].

### 1.1.2 Sampling

-   **Inversion.** If $F$ is the cumulative distribution, $x = F^{- 1}(\xi)$ \[2, Sec. 3.1\]. The free-flight distance has $f(s) = \Sigma_{t}e^{- \Sigma_{t}s}$, so

$$s = - \frac{\ln\xi}{\Sigma_{t}}. \tag{1.3}$$

-   **Isotropic direction:** $\mu = 2\xi_{1} - 1$, $\varphi = 2\pi\xi_{2}$, $\Omega = \left( \sqrt{1 - \mu^{2}}\cos\varphi,\sqrt{1 - \mu^{2}}\sin\varphi,\mu \right)$.
-   **Uniform point in a sphere:** $r = R\,\xi^{1/3}$ (inversion of $F(r) = r^{3}/R^{3}$).
-   **Discrete events:** choose scatter, fission or capture with probabilities $\Sigma_{s}/\Sigma_{t}$, $\Sigma_{f}/\Sigma_{t}$, $\Sigma_{c}/\Sigma_{t}$ using one $\xi$ \[2, Sec. 3.3\].
-   **Rejection** for distributions without an invertible CDF, such as the Watt fission spectrum $f(E) \propto e^{- E/a}\sinh\sqrt{bE}$ \[2, Sec. 3.5\]; the algorithm we use in the Geant4 application (Chapter 7) was checked by sampling $4 \times 10^{5}$ energies: the sample means 2.307 MeV (Cf-252, $a = 1.025$ MeV, $b = 2.926$ MeV$^{- 1}$) and 2.028 MeV (U-235) agree with the exact Watt mean $3a/2 + a^{2}b/4$ = 2.306 and 2.031 MeV.
-   **Markov-chain sampling** (Metropolis, M(RT)$^{2}$) when only ratios $f(x\prime)/f(x)$ are available \[6\], \[2, Sec. 3.7\]: the walker proposes $x\prime$ and accepts with probability $\min\left\lbrack 1,f(x\prime)/f(x) \right\rbrack$. Detailed balance makes $f$ the stationary distribution; the price is that successive samples are *correlated*.

### 1.1.3 Neutron transport as a random walk

The integral form (0.3) of the transport equation is a Neumann series: the collision density is the sum of contributions of neutrons that have made $0,1,2,\ldots$ collisions. Simulating flights and collisions with the physical probabilities (“analog” Monte Carlo) samples exactly this series \[1, Sec. 7-3\], \[2, Secs. 6.1–6.4\], \[4\]. Scores (“tallies”) convert the random walks into estimates:

-   **collision estimator** of the scalar flux in a volume $V$: $\widehat{\phi} = \frac{1}{NV}\sum_{\text{collisions in }V}^{}\frac{1}{\Sigma_{t}}$;
-   **track-length estimator:** $\widehat{\phi} = \frac{1}{NV}\sum_{\text{tracks in }V}^{}\ell$ (better in thin or void regions; used in our Geant4 detectors);
-   **next-event (point-detector) estimator:** $\widehat{\phi}\left( \mathbf{r}_{d} \right) = \sum\frac{p\left( \Omega \rightarrow \Omega_{d} \right)\, e^{- \tau}}{\left| \mathbf{r}_{d} - \mathbf{r} \right|^{2}}$ (MCNP F5, SCALE pointDetector) — unbiased but with infinite variance if collisions can occur arbitrarily close to $\mathbf{r}_{d}$ \[1, Sec. 7-7\], \[4\].

![Analog Monte Carlo in a slab: each history is a random sequence of free flights (straight lines) and collisions (dots) that ends in transmission, reflection or absorption.](media/rId34.png){width=80%}

### 1.1.4 The $k$-eigenvalue and power iteration

Writing (0.1) as $L\psi = \frac{1}{k}F\psi$, with $L$ the transport-loss-minus-scattering operator and $F$ the fission operator, the source iteration

$$S^{(g + 1)} = \frac{1}{k^{(g)}}FL^{- 1}S^{(g)},\quad\quad k^{(g + 1)} = \frac{\langle FL^{- 1}S^{(g)}\rangle}{\langle S^{(g)}\rangle} = k^{(g)}\frac{\langle S^{(g + 1)}\rangle}{\langle S^{(g)}\rangle} \tag{1.4}$$

converges to the fundamental mode. Monte Carlo performs exactly this power iteration, with $L^{- 1}$ evaluated by random walks of one *generation* (cycle) of $N$ neutrons \[1, Sec. 7-8\], \[11\]. If the source is expanded in the eigenfunctions $S_{n}$ of $FL^{- 1}$, with eigenvalues $k_{0} > \left| k_{1} \right| \geq \ldots$,

$$S^{(g)} \propto S_{0} + \sum_{n \geq 1}^{}a_{n}(\frac{k_{n}}{k_{0}})^{g}S_{n}, \tag{1.5}$$

so the error in the *source* decays like $\left( k_{1}/k_{0} \right)^{g}$. The **dominance ratio** $DR = k_{1}/k_{0}$ controls (i) how many inactive generations are needed and (ii) how strongly successive generations are correlated (Section 1.7). The eigenvalue $k$ converges faster than the source shape, because it is a ratio of integrals \[11\].

![Power iteration: an arbitrary starting source loses its higher harmonics generation by generation and settles into the fundamental mode (schematic, dominance ratio 0.6).](media/rId38.png){width=80%}

![Analog Monte Carlo k-eigenvalue algorithm as implemented in mc_keff.py / mc_keff.f90.](media/rId41.png){width=80%}

## 1.2 (b) Analytical scheme

**Expected value of the collision estimator.** Let $C\left( \mathbf{r} \right)$ be the collision density (collisions per cm$^{3}$ per source neutron). Since $C = \Sigma_{t}\phi$, the score $\nu\Sigma_{f}/\Sigma_{t}$ per collision has expectation

$$E\left\lbrack \sum_{\text{coll}}^{}\frac{\nu\Sigma_{f}}{\Sigma_{t}} \right\rbrack = \int\frac{\nu\Sigma_{f}}{\Sigma_{t}}C\, dV = \int\nu\Sigma_{f}\phi\, dV, \tag{1.6}$$

the number of fission neutrons produced per source neutron, i.e. the generation multiplication. Dividing by the number of starters gives $k_{g}$ — the estimator used in our codes.

**Survival biasing (implicit capture).** Instead of killing a neutron with probability $\Sigma_{a}/\Sigma_{t}$, multiply its weight by $c = \Sigma_{s}/\Sigma_{t}$ at every collision. The expected weight leaving a collision is unchanged ($c \cdot 1$), so the estimator remains unbiased; the variance falls because the absorption “coin flip” is removed. When the weight falls below $w_{low}$, **Russian roulette** keeps the neutron with probability $w/w_{s}$ and resets its weight to $w_{s}$ — again preserving the expectation \[1, Sec. 7-6\], \[4\].

**Variational principle (hydrogen).** For any normalisable trial function $\psi_{\alpha}$,

$$E(\alpha) = \frac{\langle\psi_{\alpha}|H|\psi_{\alpha}\rangle}{\langle\psi_{\alpha}|\psi_{\alpha}\rangle} = \int\frac{\left| \psi_{\alpha} \right|^{2}}{\int\left| \psi_{\alpha} \right|^{2}}\, E_{L}\left( \mathbf{r} \right)\, d^{3}r\  \geq \ E_{0},\quad\quad E_{L} = \frac{H\psi_{\alpha}}{\psi_{\alpha}}. \tag{1.7}$$

$E(\alpha)$ is the mean of the *local energy* over $\left| \psi_{\alpha} \right|^{2}$, which Metropolis sampling delivers without knowing the normalisation \[2, Sec. 8.1\], \[6\]. For $\psi_{\alpha} = e^{- \alpha r}$:

$$E_{L}(r) = - \frac{\alpha^{2}}{2} + \frac{\alpha - 1}{r},\quad\quad E(\alpha) = \frac{\alpha^{2}}{2} - \alpha. \tag{1.8}$$

At $\alpha = 1$ the trial function is the exact eigenfunction, $E_{L} \equiv - 1/2$ everywhere and $\operatorname{Var}\left( E_{L} \right) = 0$: the **zero-variance property**. The same principle — the score is constant when the sampling density equals the importance — underlies zero-variance transport games \[2, Sec. 6.5\] and the CADIS method of Chapter 8.

## 1.3 (c) Numerical schemes

The $k$-eigenvalue algorithm is shown in the flowchart of Section 1.1. Its ingredients:

1.  **Generation loop.** $N$ starters; skip $n_{inactive}$ generations; average $n_{active}$.
2.  **History loop.** Free flight (1.3), distance to boundary $d_{b}$ (slab: $(a - x)/\mu$ or $( - a - x)/\mu$; sphere: $d_{b} = - \mathbf{r} \cdot \Omega + \sqrt{\left( \mathbf{r} \cdot \Omega \right)^{2} - \left( r^{2} - R^{2} \right)}$), collision type with one $\xi$.
3.  **Fission bank.** $\lfloor\nu/k_{g - 1} + \xi\rfloor$ sites per fission, so the expected bank size stays $\approx N$; the bank is then resampled to exactly $N$ sites.
4.  **Diagnostics.** $k_{g}$; Shannon entropy $H_{g} = - \sum_{j}^{}p_{j}\log_{2}p_{j}$ of the source over 20 spatial bins \[11\].

The fixed-source code (mc_fixed) follows a normally incident beam through a slab and scores transmission and reflection, in analog or survival-biasing mode. The variational code (vmc_h) is shown below.

![Variational Monte Carlo (Metropolis) algorithm as implemented in vmc_h.py / vmc_h.f90.](media/rId47.png){width=80%}

## 1.4 (d) Codes — Python 3 and Fortran 90

Four programs, each in both languages (full listings in Appendix C):

| **Program**              | **Purpose**                                       | **Key routines**                                                                         |
|------------------------|------------------------|------------------------|
| `rng.py` / `rng_mod.f90` | 48-bit LCG $x_{n + 1} = 5^{19}x_{n} \bmod 2^{48}$ | `next()` / `rng()`: product split into 24-bit halves so every intermediate is $< 2^{49}$ |
| `mc_keff`                | analog $k$-eigenvalue, slab/sphere                | `iso_dir`, `bin_of`, generation loop, bank resampling                                    |
| `mc_fixed`               | beam transmission, analog / implicit capture      | history loop, Russian roulette                                                           |
| `vmc_h`                  | VMC hydrogen                                      | Metropolis step, local energy, blocking                                                  |

**The portable generator.** The multiplicative generator with $g = 5^{19}$ and modulus $2^{48}$ is the classical MCNP generator. A direct product $g\, x_{n}$ overflows 64-bit integers, so both codes write $x = x_{h}2^{24} + x_{l}$ and $g = g_{h}2^{24} + g_{l}$ and use

$$g\, x \bmod 2^{48} = \left\lbrack x_{l}g_{l} + 2^{24}\left( \left( x_{h}g_{l} + x_{l}g_{h} \right) \bmod 2^{24} \right) \right\rbrack \bmod 2^{48}, \tag{1.9}$$

in which every product is below $2^{48}$. The Fortran kernel is

```fortran
function rng() result(xi)
  real(dp) :: xi
  integer(i8) :: x_hi, x_lo, mid
  x_hi = state / M24 ;  x_lo = mod(state, M24)
  mid   = mod(x_hi*G_LO + x_lo*G_HI, M24)
  state = mod(x_lo*G_LO + mid*M24, M48)
  xi = real(state, dp) / real(M48, dp)
end function rng
```

**The collision kernel** (Python; the Fortran is line-for-line identical):

```python
while True:
    s = -math.log(r.next()) / SIG_T              # free flight, Eq. (1.3)
    db = distance_to_boundary(p, u)
    if s >= db:
        break                                     # leakage
    p = [p[i] + s * u[i] for i in range(len(p))]
    k_sum += nu * SIG_F / SIG_T                   # collision estimator, Eq. (1.6)
    xi = r.next()
    if xi < p_s:   u = iso_dir()                  # scatter
    elif xi < p_f:                                # fission
        for _ in range(int(nu / k_prev + r.next())):
            new_bank.append(tuple(p))
        break
    else:          break                          # capture
```

**Cross-check.** Because the two implementations consume random numbers in the same order, they produce the same histories. For Ua-1-0-SP with $N = 2000$, 20 inactive and 100 active generations both give $k = 1.001011$; for the 1000-history, 50-generation test both print $k = 1.003428 \pm 0.003874$ and identical flux shapes; mc_fixed and vmc_h agree to every printed digit as well. This *bitwise* agreement is a far stronger test than agreement “within statistics”: any discrepancy in logic shows up as a different number.

**Build and run.**

```bash
gfortran -O2 -ffp-contract=off rng_mod.f90 mc_keff.f90 -o mc_keff
./mc_keff sphere 7.428998 Ua 20000 100 500       # python3 mc_keff.py ... same arguments
```

(`-ffp-contract=off` forbids fused multiply–add contractions, which would change rounding and break the bitwise agreement.)

### Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

{{CODE:python:../lecture_codes/code/mc/mc_keff.py}}

{{CODE:fortran:../lecture_codes/code/mc/mc_keff.f90}}

{{CODE:python:../lecture_codes/code/mc/mc_fixed.py}}

{{CODE:fortran:../lecture_codes/code/mc/mc_fixed.f90}}

{{CODE:python:../lecture_codes/code/mc/vmc_h.py}}

{{CODE:fortran:../lecture_codes/code/mc/vmc_h.f90}}

## 1.5 (e) Verification

**Exact critical systems.** Table 1.1 compares $k$ with the exact value 1 for the four benchmarks ($N = 20\, 000$, 100 inactive, 500 active generations; Fortran timings on one core).

| **Problem \[7\]** | $k$ **(MC)** | $\sigma$ | $(k - 1)/\sigma$ | **time (s)** |
|-------------------|--------------|----------|------------------|--------------|
| PUb-1-0-SL        | 0.999188     | 0.000321 | −2.53            | 1.1          |
| PUb-1-0-SP        | 1.000422     | 0.000371 | +1.14            | 1.8          |
| Ua-1-0-SL         | 0.999760     | 0.000346 | −0.69            | 1.3          |
| Ua-1-0-SP         | 1.000010     | 0.000360 | +0.03            | 2.1          |

*Table 1.1 — Analog Monte Carlo* $k$ *against exact transport solutions.*

Three of four results lie within $1.2\sigma$. The $- 2.5\sigma$ slab result is **not** a bug: rerunning with five times as many histories per generation gives $0.999840 \pm 0.000150$ ($- 1.1\sigma$), and a different seed gives $1.000108 \pm 0.000349$ ($+ 0.3\sigma$). With four independent tests, one $2.5\sigma$ excursion has a probability of a few per cent — the student should learn to treat such a result by *repeating with independent seeds*, not by “fixing” the code.

**Fixed source with an exact answer.** For a pure absorber ($c = 0$) the transmission is $e^{- T}$; the convergence study of Section 1.6 uses $T = 2$ ($e^{- 2} = 0.135335$). With scattering ($T = 2$, $c = 0.9$, $10^{6}$ histories) the analog and implicit estimates, $0.35641 \pm 0.00048$ and $0.35697 \pm 0.00041$, agree with the independent deterministic $S_{16}$ first-collision result $0.35648$ of Chapter 2.

**Spatial shape.** The Ua-1-0-SP fundamental mode tallied per unit volume is compared with diffusion theory in the figure below; Sood et al. give transport flux ratios only for the slabs, which are checked with $S_{N}$ in Chapter 2.

![Fundamental-mode flux in the one-group Godiva sphere, Monte Carlo against diffusion theory. Diffusion predicts k=0.952 for this exactly critical sphere.](media/rId52.png){width=80%}

**Hydrogen.** VMC gives $E(1.0) = - 0.500000$ with zero variance, and every other $\alpha$ lies above $- 1/2$ and on the exact curve $\alpha^{2}/2 - \alpha$ within error bars (Table 1.2).

| $\alpha$                      | **0.6**     | **0.8**     | **0.9**     | **1.0**   | **1.1**     | **1.2**     | **1.4**     |
|---------|---------|---------|---------|---------|---------|---------|---------|
| VMC $E(\alpha)$               | −0.4236(52) | −0.4831(27) | −0.4965(14) | −0.500000 | −0.4948(13) | −0.4792(31) | −0.4203(65) |
| exact $\alpha^{2}/2 - \alpha$ | −0.4200     | −0.4800     | −0.4950     | −0.5000   | −0.4950     | −0.4800     | −0.4200     |
| Var$\left( E_{L} \right)$     | 0.0523      | 0.0268      | 0.0082      | 0         | 0.0110      | 0.0490      | 0.2914      |

*Table 1.2 — VMC for hydrogen,* $10^{5}$ *steps per* $\alpha$*,* $\delta = 1$*, blocking errors in parentheses.*

![Left: VMC energy versus the variational parameter, with the exact curve; right: variance of the local energy, which vanishes at the exact eigenfunction.](media/rId55.png){width=80%}

## 1.6 (f) Normalisation, eigen-structure, generating functions, error and convergence

**Normalisation.** Monte Carlo tallies are normalised *per source particle*. In a fixed-source problem the physical rate follows by multiplying with the source strength (for Cf-252 the neutron emission rate per microgram \[VERIFY: ≈ 2.3×10⁶ n s⁻¹ µg⁻¹\]). In a $k$-calculation tallies are per fission-source neutron; the absolute level is fixed only by the reactor power. Because the Metropolis algorithm samples $|\psi|^{2}$ up to a constant, VMC never needs $\int|\psi|^{2}$ — the normalisation cancels in (1.7).

**Eigenvalues and eigenfunctions.** The Monte Carlo $k$-calculation is a stochastic power iteration (1.4); its output is the largest eigenvalue $k_{0}$ and the fundamental eigenfunction (the converged fission source). Higher modes are not computed, but they set the convergence rate through the dominance ratio, Eq. (1.5). For the one-group diffusion model of a slab of half-width $a$ the modes are $\cos B_{n}x$ with $B_{n} = (2n + 1)\pi/\left( 2\widetilde{a} \right)$ and

$$k_{n} = \frac{\nu\Sigma_{f}}{\Sigma_{a} + DB_{n}^{2}},\quad\quad DR = \frac{k_{1}}{k_{0}} = \frac{1 + L^{2}B_{0}^{2}}{1 + 9L^{2}B_{0}^{2}},\quad L^{2} = \frac{D}{\Sigma_{a}}, \tag{1.10}$$

*Note.* Eq. (1.10) is the dominance ratio among the modes that are **symmetric** about the mid-plane, the ones excited by a symmetric starting source. The antisymmetric mode $\sin(2B_0x)$ has $k_1/k_0 = (1+L^2B_0^2)/(1+4L^2B_0^2)$; it is absent at the start but is fed by the statistical noise, so it governs the generation-to-generation correlation of a long Monte Carlo run.

which approaches 1 for large, loosely coupled systems: the 60 cm PUb slab used below has $DR \approx 0.95$, the small benchmark slabs about 0.4 (Chapter 2).

**Generating functions.** Two generating functions are central to Monte Carlo.

1.  *The characteristic function* $\varphi_{g}(t) = E\left\lbrack e^{itg} \right\rbrack$. The characteristic function of $\sqrt{N}\left( {\bar{G}}_{N} - G \right)$ is $\left\lbrack \varphi_{g - G}\left( t/\sqrt{N} \right) \right\rbrack^{N} = \left\lbrack 1 - \sigma^{2}t^{2}/2N + o(1/N) \right\rbrack^{N} \rightarrow e^{- \sigma^{2}t^{2}/2}$, which is the proof of the CLT (1.2) \[2, Secs. 2.7–2.8\]. The cumulant generating function $\ln\varphi$ also shows that the next correction is proportional to the skewness$/\sqrt{N}$ — the reason MC confidence intervals are unreliable for heavy-tailed scores (Section 1.7).
2.  *The probability generating function of the fission multiplicity,* $G(z) = \sum_{\nu}^{}p_{\nu}z^{\nu}$. Its derivatives give the factorial moments, $\bar{\nu} = G\prime(1)$ and $\overline{\nu(\nu - 1)} = G''(1)$. The second factorial moment controls the correlated “bursts” of neutrons from one fission, which neutron-multiplicity counters (He-3 detectors around a Cf-252 source, as in Chapter 7) exploit; for Cf-252 spontaneous fission $\bar{\nu} \approx 3.76$ \[VERIFY against an evaluated data file\]. Our one-group codes use the simplest unbiased multiplicity sampling, $\lfloor\nu/k + \xi\rfloor$, which preserves $\bar{\nu}$ but not $G''(1)$ — harmless for $k$, wrong for multiplicity-counting tallies.

**Convergence theory and observed order.** For an unbiased estimator the root-mean-square error is $\sigma/\sqrt{N}$, so the theoretical order is $- 1/2$ in $N$. The figure below shows the RMS error over 20 independent seeds for the pure-absorber transmission ($T = 2$); the fitted slope is **−0.493**, against the theoretical −0.5, and the code’s own error estimate (mean of the 20 $s/\sqrt{N}$ values) lies on the measured RMS error — the variance estimator is itself unbiased here because histories are independent.

![Observed versus theoretical order of convergence for Monte Carlo.](media/rId59.png){width=80%}

**Efficiency (FOM).** Table 1.3 shows the effect of survival biasing with Russian roulette ($w_{low} = 0.1$, $w_{s} = 0.5$; $10^{6}$ histories, Fortran).

| $T$ **(mfp)** | $c$ | **Tr (analog)** | **FOM analog** | **Tr (implicit)** | **FOM implicit** | **gain** |
|-----------|-----------|-----------|-----------|-----------|-----------|-----------|
| 2             | 0.9 | 0.35641(48)     | 4.4×10⁶        | 0.35697(41)       | 6.7×10⁶          | 1.5      |
| 5             | 0.9 | 0.07665(27)     | 4.7×10⁵        | 0.07682(19)       | 7.5×10⁵          | 1.6      |
| 10            | 0.9 | 0.005543(74)    | 2.3×10⁴        | 0.005624(42)      | 6.4×10⁴          | 2.8      |
| 10            | 0.5 | 0.000125(11)    | 2.0×10³        | 0.000153(9)       | 3.1×10³          | 1.5      |

*Table 1.3 — Figure of merit for analog and survival-biased Monte Carlo. The FOM drops by more than three orders of magnitude between 2 and 10 mean free paths: the deep-penetration problem.*

Survival biasing helps, most in the thick, highly scattering case, but cannot cure deep penetration: what is needed is importance sampling that pushes particles *towards* the detector — weight windows generated from an adjoint (deterministic) calculation, i.e. CADIS (Chapter 8) \[13\].

## 1.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — unconverged fission source.** In a large system the source shape converges as ${DR}^{g}$. In a PUb slab of half-thickness 60 cm (DR ≈ 0.95) we started all neutrons at $x = 0.98a$. Within ten generations $k_{g}$ looked “reasonable” (mean 1.92, against 2.28 at convergence), but the Shannon entropy took **≈ 100 generations** to reach its plateau. Any tally accumulated before that is biased. The cure is to monitor $H_{g}$, not just $k_{g}$, and to start from a source spread over all fissile material \[11\].

![Pitfall: k_g converges long before the source distribution; the Shannon entropy reveals it.](media/rId63.png){width=80%}

**Pitfall 2 — correlated generations make error bars too small.** The textbook error $s/\sqrt{n_{active}}$ assumes independent generations; power iteration correlates them. We ran 30 independent replicas of the 60 cm slab ($N = 500$, 60 inactive, 200 active) and compared the *true* scatter of the replica means with the *quoted* $\sigma$:

| **Tally**                   | **quoted** $\sigma$ **(mean of 30)** | **true** $\sigma$ **(spread of 30 replicas)** | **ratio** |
|------------------|------------------|------------------|------------------|
| $k_{eff}$ (global)          | 0.00598                              | 0.00618                                       | **1.03**  |
| flux in bin 2 of 20 (local) | 0.00911                              | 0.0711                                        | **7.8**   |

The global $k$ is almost insensitive, but the local flux has a lag-1 autocorrelation of 0.74 between generations and its error bar is too small by a factor of eight. This is the classic real-world failure of Monte Carlo criticality calculations \[11\].

**Pitfall 3 — correlated Markov-chain samples (VMC).** With a small Metropolis step ($\delta = 0.2$, acceptance 0.96) the naive error of $E$ is $2.0 \times 10^{- 4}$, but the blocking analysis plateaus at $2.8 \times 10^{- 3}$ — **14 times larger**. Always analyse the error as a function of block size and quote the plateau.

![Pitfall: naive error versus blocked error for correlated Metropolis samples.](media/rId66.png){width=80%}

**Pitfall 4 — a bad random-number generator.** Kalos and Whitlock’s example generator $x_{n + 1} = \left( 2^{18} + 1 \right)x_{n} + 1 \bmod 2^{35}$ \[2, Eq. 9.22, Sec. 9.3.2\] puts all consecutive pairs on two lines (figure below). Remarkably, it still estimates $\pi$ from $P\left( \xi_{1}^{2} + \xi_{2}^{2} < 1 \right)$ acceptably (3.1445 against 3.1426 for the good generator, $2 \times 10^{5}$ pairs) — the lesson is that *passing one test proves nothing*; a transport calculation that uses consecutive pairs (direction cosines!) would be badly wrong.

![Pitfall: consecutive pairs from a good and a bad linear congruential generator.](media/rId69.png){width=80%}

**Further pitfalls (discussed in the exercises).** (i) Point detectors inside or next to scattering media have infinite variance unless an exclusion sphere is used; (ii) a tally with a few huge scores (heavy tail) can look converged while being biased — check the variance of the variance and the FOM history \[4\]; (iii) the population-control step introduces an $O(1/N)$ bias in $k$; (iv) Monte Carlo cannot detect errors in the *nuclear data* — the one-group “Godiva” sphere is exactly critical by construction, the real Godiva only within the data uncertainty.

**Key points to remember.** (1) Sample distances with $s = - \ln\xi/\Sigma_{t}$, directions isotropically, events by their probabilities. (2) The error falls as $1/\sqrt{N}$ in any dimension; the figure of merit $1/\left( R^{2}T \right)$ measures efficiency. (3) A $k$-calculation is a power iteration over generations: discard inactive generations until the Shannon entropy is flat. (4) Error bars assume independent samples — correlated generations or Metropolis steps make them too small. (5) A good random-number generator is essential; passing one test proves nothing.

## 1.8 (h) Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**1.1** Derive the sampling rule $r = R\xi^{1/3}$ for a uniform point in a sphere, and the rule for a point uniformly distributed on its surface.

**1.2** Show that the collision estimator $\sum\nu\Sigma_{f}/\Sigma_{t}$ and the absorption estimator (score $\nu\Sigma_{f}/\Sigma_{a}$ at each absorption) have the same expectation. Which has the smaller variance in a highly scattering medium?

**1.3** For the pure absorber, the analog transmission score is Bernoulli with $p = e^{- T}$. Derive the relative error after $N$ histories and the number of histories needed for 1% relative error at $T = 2$, 5, 10 mean free paths.

**1.4** Prove that survival biasing with Russian roulette is unbiased, and show why it does *not* change the FOM for a pure absorber.

**1.5** Show that for $\psi_{\alpha} = e^{- \alpha r}$, $E_{L} = - \alpha^{2}/2 + (\alpha - 1)/r$, and derive $E(\alpha)$ and $\operatorname{Var}\left( E_{L} \right) = (\alpha - 1)^{2}\langle r^{- 2}\rangle - \left\lbrack (\alpha - 1)\langle r^{- 1}\rangle \right\rbrack^{2}$ in closed form.

**1.6** Use the Gaussian trial function $\psi_{\beta} = e^{- \beta r^{2}}$ to find the optimal $\beta$ and the variational energy. By how much does it exceed $- 1/2$?

**1.7** Using Eq. (1.10), compute the dominance ratio of a one-group PUb slab of half-thickness 60 cm and estimate the number of generations needed to reduce a first-harmonic source error by $10^{- 3}$. Compare with the entropy figure.

**1.8** Given the multiplicity distribution $p_{0},\ldots,p_{6}$ of a fissioning nuclide, write $G(z)$, and express $\bar{\nu}$ and the Diven factor $D = \overline{\nu(\nu - 1)}/{\bar{\nu}}^{2}$ in terms of $G$.

## References for Chapter 1

\[1\] Lewis & Miller (1984), Secs. 7-3 (pp. 309 ff.), 7-4, 7-6 (p. 327 ff.), 7-7, 7-8 (p. 350 ff.). \[2\] Kalos & Whitlock (2008), Secs. 2.6–2.8, 3.1, 3.3, 3.5, 3.7, 6.1–6.5, 8.1, 9.3.2 (Eq. 9.22). \[4\] Lux & Koblinger (1991), Chs. 3, 6, 7. \[6\] Metropolis et al. (1953). \[7\] Sood, Forster & Parsons (2003), Tables 5, 11, problems 6, 8, 12, 14. \[11\] Brown (2006). \[13\] Wagner & Haghighat (1998).

# Chapter 2 — Deterministic Methods and Their Solutions

> **In simple words.** Deterministic methods do not play games: they cut the problem into small pieces — space into cells, angle into a few directions, energy into groups — and solve the resulting algebraic equations exactly. The answer has no statistical noise, but it carries a *discretisation error* that shrinks as the pieces get smaller. Diffusion theory is the simplest such method; discrete ordinates ($S_{N}$), $P_{N}$ and collision probabilities are more accurate transport methods.

## 2.1 (a) Theory and illustration: the family of deterministic solvers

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

![Logic of a discrete-ordinates k-eigenvalue solver: outer power iteration, inner source iteration, sweeps, optional DSA (sn_slab.py / sn_slab.f90).](media/rId76.png){width=80%}

## 2.2 (b) Analytical schemes and derivations

### 2.2.1 Legendre expansion, $P_{N}$ and diffusion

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

### 2.2.2 Discrete ordinates and Gauss quadrature

Collocating (0.2) at $N$ directions and replacing $\int d\mu$ by $\sum_{n}^{}w_{n}$ gives the $S_{N}$ equations \[1, Sec. 3-2\]

$$\mu_{n}\frac{d\psi_{n}}{dx} + \Sigma_{t}\psi_{n} = \frac{1}{2}\left\lbrack \Sigma_{s}\sum_{m}^{}w_{m}\psi_{m} + \frac{\nu\Sigma_{f}}{k}\sum_{m}^{}w_{m}\psi_{m} + S \right\rbrack. \tag{2.6}$$

With **Gauss–Legendre** nodes — the zeros of $P_{N}$ — and weights $w_{n} = 2/\left\lbrack \left( 1 - \mu_{n}^{2} \right)P_{N}\prime\left( \mu_{n} \right)^{2} \right\rbrack$ (DLMF 3.5(v), 18.2) the quadrature integrates polynomials of degree $2N - 1$ exactly, and in slab geometry with isotropic scattering $S_{N}$ is equivalent to $P_{N - 1}$ \[1, Sec. 3-2\]. At a vacuum boundary, however, $\psi(\mu)$ is *discontinuous* at $\mu = 0$ (zero for incoming, finite for outgoing directions) and a full-range rule converges only algebraically. **Double-Gauss** (Gauss on each half-range) integrates half-range moments — the quantities that enter leakage — exactly and restores rapid convergence; this is demonstrated in Section 2.6.

### 2.2.3 Diamond difference

Integrating (2.6) over cell $i$ of width $\Delta_{i}$ gives the exact balance \[1, Eqs. 3-36, 3-37\]

$$\mu_{n}\left( \psi_{i + 1/2,n} - \psi_{i - 1/2,n} \right) + \Sigma_{t}\Delta_{i}\psi_{i,n} = \Delta_{i}q_{i,n}, \tag{2.7}$$

and the **diamond-difference** closure $\psi_{i,n} = \frac{1}{2}\left( \psi_{i + 1/2,n} + \psi_{i - 1/2,n} \right)$ \[1, Eq. 3-39\] yields, for $\mu_{n} > 0$ \[1, Eqs. 3-40, 3-41\],

$$\psi_{i,n} = \frac{q_{i,n} + \frac{2\left| \mu_{n} \right|}{\Delta_{i}}\psi_{i - 1/2,n}}{\Sigma_{t} + \frac{2\left| \mu_{n} \right|}{\Delta_{i}}},\quad\quad\psi_{i + 1/2,n} = 2\psi_{i,n} - \psi_{i - 1/2,n}, \tag{2.8}$$

and the mirror image for $\mu_{n} < 0$ \[1, Eqs. 3-42, 3-43\].

![Left: the eight S_8 Gauss–Legendre directions; right: the diamond-difference cell, in which the cell-average flux is the mean of the two edge fluxes.](media/rId82.png){width=80%}

The scheme is second-order accurate and conserves particles, but for a source-free cell it predicts $\psi_{out}/\psi_{in} = (1 - \tau/2\mu)/(1 + \tau/2\mu)$, $\tau = \Sigma_{t}\Delta$, which is **negative** when $\tau > 2\mu$ (Section 2.7).

### 2.2.4 Fourier analysis of source iteration and DSA — the eigenvalues of the iteration

Consider an infinite homogeneous medium and an error mode $\epsilon^{\ell}(x) = \omega^{\ell}e^{i\lambda\Sigma_{t}x}$. One transport sweep multiplies it by \[8, Sec. 2\]

$$\omega_{SI}(\lambda) = c\int_{0}^{1}\frac{d\mu}{1 + \lambda^{2}\mu^{2}} = c\,\frac{\arctan\lambda}{\lambda},\quad\quad\rho_{SI} = \sup_{\lambda}\left| \omega_{SI} \right| = c\quad(\lambda \rightarrow 0). \tag{2.9}$$

The slowest error modes are the flat ($\lambda \rightarrow 0$) ones — exactly the modes that diffusion describes well. Adding the diffusion correction gives

$$\omega_{DSA}(\lambda) = cA - \frac{c\,(1 - cA)}{\lambda^{2}/3 + 1 - c},\quad\quad A = \frac{\arctan\lambda}{\lambda},\quad\quad\rho_{DSA} = \sup_{\lambda}\left| \omega_{DSA} \right| \leq 0.2247\, c, \tag{2.10}$$

which we evaluated numerically: $\rho_{DSA} = 0.0958,\ 0.1664,\ 0.1939,\ 0.2214,\ 0.2243$ for $c = 0.5,\ 0.8,\ 0.9,\ 0.99,\ 0.999$, approaching the bound $0.22467c$ as $c \rightarrow 1$ (where Eq. 2.10 reduces to $A - 3(1 - A)/\lambda^{2}$). These eigenvalues of the iteration operator are the theory against which the measured spectral radii of Section 2.6 are compared.

### 2.2.5 Collision probabilities

Dividing the slab into regions with flat emission density $q_{i}$, Eq. (0.3) becomes $\Sigma_{t}V_{j}\phi_{j} = \sum_{i}^{}P_{ij}V_{i}q_{i}$, where $P_{ij}$ is the probability that a neutron born uniformly and isotropically in region $i$ suffers its next collision in region $j$ \[1, Secs. 5-3, 5-6\]. For equal optical thicknesses $\tau$ and a gap of optical thickness $t$ between the regions,

$$P_{ii} = 1 - \frac{1}{\tau}\left\lbrack \frac{1}{2} - E_{3}(\tau) \right\rbrack,\quad\quad P_{ij} = \frac{1}{2\tau}\left\lbrack E_{3}(t) - 2E_{3}(t + \tau) + E_{3}(t + 2\tau) \right\rbrack, \tag{2.11}$$

with $E_{3}$ the exponential integral (DLMF 8.19 \[9\]). The $k$-eigenvalue follows from the dense generalised eigenproblem $\left( \Sigma_{t}I - \Sigma_{s}P^{T} \right)\phi = \frac{1}{k}\nu\Sigma_{f}P^{T}\phi$.

### 2.2.6 Transport eigenfunctions (Case’s method)

The source-free, one-group slab equation with isotropic scattering $c < 1$ has separable solutions $\psi = \phi_{\nu}(\mu)e^{- x/\nu}$ \[1, Sec. 3-2\]. The discrete pair $\pm \nu_{0}$ satisfies

$$1 = c\,\nu_{0}\tanh^{- 1}\left( \frac{1}{\nu_{0}} \right),\quad\quad\phi_{\nu_{0}}(\mu) = \frac{c\nu_{0}}{2\left( \nu_{0} - \mu \right)}, \tag{2.12}$$

while a continuum of singular eigenfunctions $\nu \in ( - 1,1)$ describes the boundary layers. Far from boundaries only $e^{- x/\nu_{0}}$ survives: $1/\nu_{0}$ is the exact *transport* inverse diffusion length. Comparing it with diffusion theory, $\kappa = \sqrt{3(1 - c)}\,\Sigma_{t}$, shows when diffusion is accurate:

| $c$                         | **0.3**  | **0.5**  | **0.9**  | **0.99** |
|-----------------------------|----------|----------|----------|----------|
| $\nu_{0}$ (transport)       | 1.002593 | 1.044382 | 1.903205 | 5.796729 |
| $1/\nu_{0}$                 | 0.9974   | 0.9575   | 0.5254   | 0.17251  |
| diffusion $\sqrt{3(1 - c)}$ | 1.4491   | 1.2247   | 0.5477   | 0.17321  |

*Table 2.1 — The discrete eigenvalue of the transport operator against its diffusion estimate (computed by root finding on Eq. 2.12).* Diffusion is excellent for weak absorption ($c \rightarrow 1$) and fails by 45% for strong absorbers.

### 2.2.7 Hydrogen as a matrix eigenproblem

With $r_{i} = ih$, the three-point formula $u''_{i} \approx \left( u_{i + 1} - 2u_{i} + u_{i - 1} \right)/h^{2}$ turns (0.4) into a symmetric tridiagonal eigenproblem

$$\mathbf{H}\mathbf{u} = E\mathbf{u},\quad\quad H_{ii} = \frac{1}{h^{2}} + \frac{l(l + 1)}{2r_{i}^{2}} - \frac{1}{r_{i}},\quad\quad H_{i,i \pm 1} = - \frac{1}{2h^{2}}, \tag{2.13}$$

with truncation error $O\left( h^{2} \right)$. Because $\mathbf{H}$ is real symmetric, its eigenvectors are exactly orthogonal in the discrete inner product $h\sum_{i}^{}u_{i}v_{i}$ — the discrete image of \[5, Eq. 4.90\]. The Numerov alternative, of order $h^{4}$, is in Appendix B.

## 2.3 (c) Numerical schemes

-   $S_{N}$ **solver** — flowchart in Section 2.1: quadrature by Newton iteration on the recurrence (2.2); sweeps (2.8) in the direction of travel; reflective condition at $x = 0$ imposed by sweeping $\mu < 0$ first and reflecting the exiting flux; inner iterations to $10^{- 11}$, outer power iterations until $|\Delta k| < 10^{- 10}$; optional DSA with a cell-centred diffusion correction and Marshak boundaries (tridiagonal Thomas solve).
-   **Beam problems** use a *first-collision source*: the uncollided flux $e^{- \Sigma_{t}x}$ is computed analytically and only the collided flux is solved by $S_{N}$, so the delta-function in angle of the incident beam never meets the quadrature.
-   **Diffusion solver** — finite volumes in slab or sphere ($A_{i + 1/2} = r^{m}$, $V_{i} = \Delta\left( r^{m + 1} \right)/(m + 1)$), Marshak boundary, power iteration with a tridiagonal solve per outer; exact model eigenvalue from bisection on (2.5).
-   **Collision probability** (Python only, illustrative) — matrix (2.11) and a dense eigen-solve.
-   **Hydrogen** — matrix (2.13); eigenvalues by Sturm-sequence bisection, eigenvectors by inverse iteration (Fortran) or LAPACK’s tridiagonal solver (Python).

![Finite-difference hydrogen eigen-solver (fd_hydrogen.py / fd_hydrogen.f90).](media/rId91.png){width=80%}

## 2.4 (d) Codes — Python 3 and Fortran 90

| **Program**                                                               | **Python**     | **Fortran 90**  | **Cross-check**                                                                                   |
|------------------|------------------|------------------|------------------|
| $S_{N}$ slab: `keff`, `beam`, `fixed` (SI/DSA) modes; GL and double-Gauss | sn_slab.py     | sn_slab.f90     | all printed digits equal ($k$ to 8 decimals, flux ratios to 7 digits, identical iteration counts) |
| Diffusion slab/sphere                                                     | diff1d.py      | diff1d.f90      | $k$ equal to 8 digits for all four benchmarks                                                     |
| Hydrogen FD                                                               | fd_hydrogen.py | fd_hydrogen.f90 | eigenvalues and norms equal to 8–10 digits; orthogonality $< 10^{- 13}$ in both                   |
| Numerov (Appendix B)                                                      | numerov_h.py   | numerov_h.f90   | eigenvalues equal to 10 digits                                                                    |
| Collision probability                                                     | cp_slab.py     | —               | against $S_{N}$ and the exact $k$                                                                 |

**The sweep kernel** (Fortran; the Python is identical):

```fortran
do m = N/2 + 1, N                     ! mu > 0, left -> right
   am = mu(m) ; c2 = 2.0_dp*am/dx
   pin = 0.0_dp
   if (reflect) pin = psl(N + 1 - m)  ! reflective BC at x = 0
   do i = 1, nx
      pc   = (q(i) + c2*pin)/(sig_t + c2)      ! Eq. (2.8)
      pout = 2.0_dp*pc - pin                   ! diamond closure
      phi(i) = phi(i) + w(m)*pc
      pin = pout
   end do
end do
```

**Gauss–Legendre nodes** (Python): Newton iteration on $P_{N}$ with the recurrence (2.2), checked against `numpy.polynomial.legendre.leggauss` to $10^{- 16}$:

```python
for n in range(2, N + 1):
    p0, p1 = p1, ((2*n - 1)*x*p1 - (n - 1)*p0) / n     # DLMF 18.9.1
dp = N * (x*p1 - p0) / (x*x - 1.0)
x -= p1 / dp
w = 2.0 / ((1.0 - x*x) * dp * dp)
```

A practical lesson from writing the Fortran versions: Fortran is case-insensitive, so `N` (quadrature order) and `n` (loop index), `B` (buckling) and `b` (matrix diagonal), `E` and `e` all clash — the compiler reported each conflict, and the variables were renamed.

### Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

{{CODE:python:../lecture_codes/code/det/sn_slab.py}}

{{CODE:fortran:../lecture_codes/code/det/sn_slab.f90}}

{{CODE:python:../lecture_codes/code/det/diff1d.py}}

{{CODE:fortran:../lecture_codes/code/det/diff1d.f90}}

{{CODE:python:../lecture_codes/code/det/cp_slab.py}}

{{CODE:python:../lecture_codes/code/det/fd_hydrogen.py}}

{{CODE:fortran:../lecture_codes/code/det/fd_hydrogen.f90}}

## 2.5 (e) Verification

**Flux shape against the exact transport solution.** PUb-1-0-SL, $S_{32}$ double-Gauss, 1600 cells, scalar flux ratios $\phi(r)/\phi(0)$ against the exact values of Sood et al. \[7, problem 6; VERIFY table number\]:

| $r/r_{c}$          | **0.25**  | **0.50**  | **0.75**  | **1.00**  |
|--------------------|-----------|-----------|-----------|-----------|
| exact \[7\]        | 0.9701734 | 0.8810540 | 0.7318131 | 0.4902592 |
| $S_{32}$-DG (ours) | 0.9701733 | 0.8810543 | 0.7318105 | 0.4902579 |

*Table 2.2 — Agreement to 6–7 significant figures.*

**Eigenvalue — all methods on the four benchmarks.**

| **Problem** | **exact** | $S_{32}$**-DG, 1600 cells** | **CP, 400 regions** | **Monte Carlo (Table 1.1)** | **Diffusion, 800 cells** |
|------------|------------|------------|------------|------------|------------|
| PUb-1-0-SL  | 1         | 0.99999998                  | 0.9999979           | 0.99919(32)                 | 0.88912                  |
| PUb-1-0-SP  | 1         | —                           | —                   | 1.00042(37)                 | 0.94499                  |
| Ua-1-0-SL   | 1         | 1.00000006                  | 0.9999970           | 0.99976(35)                 | 0.90722                  |
| Ua-1-0-SP   | 1         | —                           | —                   | 1.00001(36)                 | 0.95192                  |

*Table 2.3 — Transport methods reproduce* $k = 1$*; diffusion theory is wrong by 5–11% in these small (1.5–5 mean-free-path) systems.* (Our $S_{N}$ code is slab-only; curvilinear $S_{N}$ requires the angular-redistribution term of \[1, Sec. 4-4\] and is set as Exercise 2.8.)

**Hydrogen** (FD, $R_{\max} = 60$, $N = 2000$, $h = 0.030$): $E_{1} = - 0.49988766$ (error $1.1 \times 10^{- 4}$), $E_{2} = - 0.12499298$, $E_{3} = - 0.05555417$; norms $1.0000000000$; largest off-diagonal overlap $6 \times 10^{- 14}$ (Fortran) and $7 \times 10^{- 17}$ (Python); $\parallel u_{n0} - u_{n0}^{exact} \parallel_{2} \approx 10^{- 4}$ for $n \leq 3$.

![Left: observed second-order convergence of the FD hydrogen eigenvalues; right: FD eigenfunctions against the exact Laguerre solutions (Eq. 0.5).](media/rId96.png){width=80%}

## 2.6 (f) Normalisation, orthogonality, eigen-structure, error and convergence

**Normalisation.** In a $k$-problem the eigenfunction is defined up to a constant; our codes normalise the power iteration by the total fission source and report shapes as $\phi(r)/\phi(0)$. In the hydrogen problem the discrete eigenvectors are normalised to $h\sum u_{i}^{2} = 1$, the trapezoidal image of $\int u^{2}dr = 1$.

**Orthogonality.** The discrete diffusion operator in slab geometry is symmetric, so its eigenvectors are orthogonal; the hydrogen matrix (2.13) is symmetric, and we measure $\max_{i \neq j}\left| \langle u_{i} \right|u_{j}\rangle| = 6 \times 10^{- 14}$. The transport operator is *not* self-adjoint: its eigenfunctions are orthogonal only to the eigenfunctions of the adjoint operator, the bi-orthogonality that underlies perturbation theory \[1, Sec. 1-6\].

**Eigen-spectrum and dominance ratio.** For a Ua slab six times the critical half-thickness the first three diffusion eigenvalues are $k_{0} = 2.0705$, $k_{1} = 1.2562$, $k_{2} = 0.6937$ (dominance ratio 0.607), with eigenfunctions $\cos B_{n}x$ (figure below). For the critical Ua slab itself the collision-probability spectrum gives $k_{1}/k_{0} = 0.412$: the power iteration gains a factor 2.4 per outer iteration.

![Left: second-order convergence of the finite-volume diffusion eigenvalue to the exact diffusion eigenvalue; right: the first three diffusion eigenfunctions of a large Ua slab.](media/rId100.png){width=80%}

**Angular convergence.** With Gauss–Legendre quadrature the $k$ error of PUb-1-0-SL falls only as $N^{- 2.10}$ — the vacuum-boundary discontinuity at $\mu = 0$. Double-Gauss quadrature reaches $5 \times 10^{- 7}$ at $S_{8}$ and $2 \times 10^{- 8}$ at $S_{16}$, below which the spatial error of 1600 cells dominates. Gauss–Legendre $S_{128}$ is less accurate than double-Gauss $S_{16}$.

![Angular convergence: full-range versus half-range (double-Gauss) quadrature.](media/rId103.png){width=80%}

**Spatial convergence.** For Ua-1-0-SL with $S_{16}$ double-Gauss, the observed order from three successive meshes, $p = \log_{2}\frac{k_{h} - k_{h/2}}{k_{h/2} - k_{h/4}}$, is **1.995, 2.000, 2.000, 1.999, 2.002** for $h$ from 0.57 to 0.009 cm, against the theoretical order 2 of diamond difference. Richardson extrapolation gives $k = 1.00000075$; the remaining $7.5 \times 10^{- 7}$ is the angular error of $S_{16}$.

![Spatial convergence of diamond difference: observed order 2.00.](media/rId106.png){width=80%}

**Diffusion** converges as $h^{- 2.000}$ to its own exact eigenvalue (0.9072213 for Ua-1-0-SL, $B = 0.336947$ cm$^{- 1}$). The convergence is to the *wrong* answer, 9% below the transport value: a perfect illustration of **verification** (solving the equations right) against **validation** (solving the right equations).

**Hydrogen** finite differences converge with observed order **1.999** (theory 2); Numerov with **3.997** (theory 4, Appendix B).

**Iterative convergence: theory against measurement.** For a 200 mean-free-path slab ($S_{8}$, $\Delta x = 0.1$ mfp) the measured spectral radius of source iteration equals $c$ to four digits (0.5000, 0.8000, …, 0.9989), as predicted by Eq. (2.9). With DSA the measured radii (0.079, 0.141, 0.168, 0.181, 0.193, 0.197) lie slightly below the infinite-medium prediction of Eq. (2.10) — finite slab and vacuum boundaries damp the worst modes — and the iteration count drops from 10 876 to 10 at $c = 0.999$.

![Source iteration and DSA: measured spectral radii and iteration counts against Fourier theory, Eqs. (2.9)–(2.10).](media/rId109.png){width=80%}

**Error estimate for an iteration.** If successive iterates differ by $\delta^{\ell}$ and the spectral radius is $\rho$, the remaining error is about $\delta^{\ell}\rho/(1 - \rho)$. At $c = 0.999$ a stopping test $\delta < 10^{- 8}$ leaves an error of $\approx 10^{- 5}$ — false convergence, unless $\rho$ is monitored.

## 2.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — full-range quadrature at vacuum boundaries.** Demonstrated above: Gauss–Legendre $S_{128}$ is worse than double-Gauss $S_{16}$ in a thin slab. Use half-range sets for slabs with free surfaces.

**Pitfall 2 — negative fluxes from diamond difference.** For a source-free cell the DD transmission factor turns negative for $\tau > 2\mu$ (figure). In a deep-penetration shield with coarse cells, negative angular — and occasionally scalar — fluxes appear and can even drive the iteration unstable. Remedies: refine the mesh near grazing directions, use the set-to-zero fix-up (implemented as an option in sn_slab.py; it conserves particles but is non-linear and loses second-order accuracy) or switch to linear-discontinuous or step-characteristic schemes \[1, Sec. 3-3\].

![Pitfall: the diamond-difference transmission factor becomes negative in optically thick cells.](media/rId113.png){width=80%}

**Pitfall 3 — ray effects** \[12\], \[1, Sec. 4-6\]. A small isotropic source in a 20 cm × 20 cm pure absorber ($\Sigma = 0.05$ cm$^{- 1}$), computed with a 2-D $S_{N}$ sweep (Python, illustrative): with 32 directions the flux on a circle of radius 7 cm, which should be constant, varies between 0 and 3.9 times its mean, and the coarse quadrature even produces negative DD values; 192 directions reduce but do not remove the ripple. Ray effects are worst for localised sources in weakly scattering media — exactly the Cf-252 detector problem of Chapter 7. Remedies: higher order, rotated or randomised quadratures, a first-collision source computed by ray tracing (our beam solver), or Monte Carlo.

![Pitfall: ray effects in 2-D S_N (log₁₀ scalar flux and flux on a circle).](media/rId116.png){width=80%}

**Pitfall 4 — an inconsistent acceleration can diverge.** Our DSA uses a cell-centred diffusion discretisation that is *not* consistent with diamond difference. At $c = 0.999$ it works for thin cells (ρ = 0.197 at $\Delta x = 0.1$ mfp; 0.109 at 0.5 mfp), degrades at 1 mfp (ρ = 0.73) and **diverges** for $\Delta x \geq 2$ mfp. A diffusion equation derived consistently from the transport discretisation (Alcouffe’s scheme; the analysis of Adams and Larsen \[8\]; the P1SA scheme of Voloschenko for weighted nodal schemes \[10\]) is unconditionally stable.

**Pitfall 5 — diffusion theory in small or heterogeneous systems.** Table 2.3: errors of 5–11% in $k$ for 1.5–5 mfp bodies; Table 2.1: the decay length is 45% wrong for strong absorbers. Diffusion also fails near sources, voids and control rods.

**Pitfall 6 — the computational box (hydrogen).** The FD eigenvalues of hydrogen depend on $R_{\max}$:

| $R_{\max}$ **(bohr)** | $E_{1}$  | $E_{2}$   | $E_{3}$    | $E_{4}$    |
|-----------------------|----------|-----------|------------|------------|
| 10                    | −0.49995 | −0.11280  | +0.0914    | +0.4051    |
| 20                    | −0.49995 | −0.124984 | −0.049917  | +0.016713  |
| 40                    | −0.49995 | −0.124997 | −0.055554  | −0.030552  |
| 80                    | −0.49995 | −0.124997 | −0.0555549 | −0.0312498 |
| exact                 | −0.5     | −0.125    | −0.0555556 | −0.03125   |

*Table 2.4 — Box-size pitfall,* $h = 0.02$*.* A box smaller than a few times $\langle r\rangle_{n} = \frac{3}{2}n^{2}$ turns bound states into spurious positive “particle-in-a-box” levels. The same error appears in reactor problems when a reflector or a void region is truncated too close to the core.

**Pitfall 7 — false convergence of slow iterations**: see the error estimate at the end of Section 2.6.

**Key points to remember.** (1) Diffusion is cheap but fails in small systems and near boundaries (5–11% error in $k$ here). (2) $S_{N}$ = solve along fixed directions; diamond difference is second order but can give negative fluxes. (3) Use half-range (double-Gauss) quadrature in slabs with free surfaces. (4) Source iteration converges like $c^{n}$ — painfully slowly for $c \rightarrow 1$; DSA fixes it. (5) Ray effects appear when few directions meet a small source. (6) Converging to *a* number is not converging to the *right* number: check the model too.

## 2.8 (h) Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**2.1** Derive the $P_{1}$ equations from (2.3) and show that the Marshak boundary condition $\phi/2 + D\phi\prime = 0$ at the right face corresponds to zero incoming partial current, $J^{-} = \phi/4 - J/2 = 0$.

**2.2** Show from the generating function (2.1) that $P_{l}(1) = 1$ and $P_{l}( - \mu) = ( - 1)^{l}P_{l}(\mu)$, and derive the recurrence (2.2).

**2.3** Prove that an $N$-point Gauss rule integrates polynomials of degree $2N - 1$ exactly. Why does a double-Gauss rule of the same total order integrate $\int_{0}^{1}\mu\psi\, d\mu$ exactly when $\psi$ is a polynomial on each half-range?

**2.4** Derive the diamond-difference transmission factor $(1 - \tau/2\mu)/(1 + \tau/2\mu)$ and show that it is the (1,1) Padé approximant of $e^{- \tau/\mu}$. What is the step-characteristic factor?

**2.5** Derive Eq. (2.9) for source iteration. Then derive Eq. (2.10) for DSA and find $\lambda$ at which $\left| \omega_{DSA} \right|$ is largest.

**2.6** Solve Eq. (2.12) for $c = 0.8$ and compare $1/\nu_{0}$ with the diffusion value. Explain why the two agree as $c \rightarrow 1$.

**2.7** For the one-group Ua slab, find the critical half-thickness predicted by diffusion theory with (a) the Marshak condition and (b) the extrapolation distance $0.7104\lambda_{tr}$. Compare with the exact 2.872934 cm.

**2.8** Write the one-dimensional spherical $S_{N}$ equation including the angular-redistribution term $\frac{1 - \mu^{2}}{r}\partial_{\mu}\psi$, and outline how the weighted-diamond scheme in angle starts the sweep at $\mu = - 1$.

## References for Chapter 2

\[1\] Lewis & Miller (1984), Secs. 1-6; 2-2, 2-4; 3-2; 3-3 (Eqs. 3-36 to 3-44, pp. 128–129); 3-5; 4-4; 4-6; Ch. 5 (Secs. 5-2, 5-3, 5-6); Ch. 6. \[3\] Duderstadt & Hamilton (1976), Ch. 5 §IV and pp. 188–200 (iterative solution, nodal methods), Eq. 5-14 (extrapolation length), Eq. 4-180. \[5\] Griffiths (1995), Eq. 4.90. \[7\] Sood, Forster & Parsons (2003), problems 6 (with flux ratios), 8, 12, 14. \[8\] Adams & Larsen (2002), Secs. 2–3. \[9\] NIST DLMF §§3.5, 8.19, 18.2, 18.9.1, 18.12.11. \[10\] Voloschenko (2011). \[12\] Lathrop (1968).

# Chapter 3 — Recurrence Relations in Both Methods

> **In simple words.** A *recurrence* is a rule that builds the next number from the previous ones: the next random number from the last one, the flux in the next cell from the flux in this cell, the next Legendre polynomial from the two before it, the next collision from the last collision. Both families of methods are full of them. A recurrence can be *stable* (small errors stay small) or *unstable* (small errors explode) — and the direction in which you run it decides which.

Almost every algorithm in these notes is, at its core, a **recurrence**: a rule that produces the next number from the previous ones. Monte Carlo is built on the recurrence of the random-number generator and on the Neumann series of collisions; deterministic methods sweep cell by cell, march in energy, and evaluate special functions by three-term recurrences. Whether a recurrence is *stable* decides whether the result is right. This chapter collects the recurrences of Chapters 1–2, adds the ones they relied on silently, and tests the stability of each.

## 3.1 (a) Theory and illustration

**Linear recurrences and their solutions.** A first-order linear recurrence $y_{n + 1} = a_{n}y_{n} + b_{n}$ propagates an error $\varepsilon_{n}$ as $\varepsilon_{n + 1} = a_{n}\varepsilon_{n}$; it is stable if $\prod\left| a_{n} \right|$ stays bounded. A three-term recurrence $y_{n + 1} + a_{n}y_{n} + b_{n}y_{n - 1} = 0$ has two independent solutions. If one of them, $f_{n}$, satisfies $f_{n}/g_{n} \rightarrow 0$ for every other solution $g_{n}$, then $f_{n}$ is the **minimal** solution and $g_{n}$ **dominant**. Computing a minimal solution in the forward direction is unstable: any rounding error excites the dominant solution, which then swamps it. The cure is to recur in the direction in which the wanted solution dominates — Miller’s backward algorithm or a continued fraction \[20\].

**The recurrences used in these notes.**

| **Where**                                | **Recurrence**                                                                                                                | **Family** | **Stable direction**                                          |
|------------------|------------------|------------------|------------------|
| Random numbers (Ch. 1)                   | $x_{n + 1} = g\, x_{n} \bmod 2^{48}$                                                                                          | MC         | exact integer arithmetic; skip-ahead $x_{n + k} = g^{k}x_{n}$ |
| Collision series (Ch. 1, 3)              | collision density $f_{n + 1} = c\, P^{T}f_{n}$ (Neumann series)                                                               | MC & det.  | converges if $\rho\left( cP^{T} \right) < 1$                  |
| Power iteration (Chs. 1, 2, 5)           | $S^{(g + 1)} = \frac{1}{k}FL^{- 1}S^{(g)}$                                                                                    | MC & det.  | converges at rate DR                                          |
| Diamond-difference sweep (Ch. 2)         | $\psi_{i + 1/2} = \frac{1 - \tau/2\mu}{1 + \tau/2\mu}\psi_{i - 1/2} + \ldots$                                                 | det.       | always bounded; oscillates if $\tau > 2\mu$                   |
| Legendre polynomials (Ch. 2)             | $(l + 1)P_{l + 1} = (2l + 1)\mu P_{l} - lP_{l - 1}$ (DLMF 18.9.1)                                                             | det.       | forward, for $\mu \in \lbrack - 1,1\rbrack$                   |
| Laguerre polynomials (hydrogen)          | DLMF 18.9.13                                                                                                                  | det.       | forward                                                       |
| Exponential integrals (CP, Ch. 2)        | $E_{n + 1}(x) = \frac{1}{n}\left\lbrack e^{- x} - xE_{n}(x) \right\rbrack$ (DLMF 8.19.12)                                     | det.       | forward; backward unstable for $n > x$                        |
| Thomas algorithm, Sturm sequence (Ch. 2) | $c\prime_{i} = c_{i}/\left( b_{i} - a_{i}c\prime_{i - 1} \right)$; $q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}$ | det.       | stable for diagonally dominant / symmetric matrices           |
| Numerov (App. B)                         | three-term recurrence for $u_{i + 1}$                                                                                         | det.       | outward for growing, inward for decaying solutions            |
| Slowing down in energy (Ch. 4)           | $F_{i}$ from $F_{k < i}$                                                                                                      | det.       | marching downward in energy                                   |

**The Neumann series: the recurrence that connects the two families.** Write the emission density after the $n$-th collision as $e_{n}$. Between collisions, neutrons stream and collide; with the collision-probability matrix $P$ of Chapter 2 \[1, Sec. 5-3\],

$$f_{n + 1} = c\, P^{T}f_{n},\quad\quad T_{n} = \sum_{i}^{}c\, f_{n,i}\, P_{i \rightarrow R},\quad\quad\phi = \sum_{n = 0}^{\infty}\phi_{n}. \tag{3.1}$$

Monte Carlo samples the terms of this series one history at a time — a neutron that has made $n$ collisions contributes to term $n$ — while the deterministic method sums the same terms by matrix–vector recurrence. Counting the collisions of each transmitted Monte Carlo neutron gives the individual terms $T_{n}$ and allows a term-by-term comparison of the two families (Section 3.5).

## 3.2 (b) Analytical schemes

**Skip-ahead for the generator.** Because $x_{n} = g^{n}x_{0} \bmod 2^{48}$, the state $k$ steps ahead is

$$x_{n + k} = \left( g^{k} \bmod 2^{48} \right)\, x_{n} \bmod 2^{48},\quad\quad g^{k}\ \text{by repeated squaring:}\ g^{k} = \prod_{j:\, k_{j} = 1}^{}g^{2^{j}}, \tag{3.2}$$

which costs $O\left( \log_{2}k \right)$ multiplications. It gives every replica, batch or parallel process its own non-overlapping stream — the basis of reproducible parallel Monte Carlo.

**Stability of the** $E_{n}$ **recurrence.** From $E_{n + 1} = \left( e^{- x} - xE_{n} \right)/n$, a perturbation $\varepsilon_{n}$ propagates forward as $\varepsilon_{n + 1} = - \frac{x}{n}\varepsilon_{n}$ and backward ($E_{n} = \left( e^{- x} - nE_{n + 1} \right)/x$) as $\varepsilon_{n} = - \frac{n}{x}\varepsilon_{n + 1}$. Forward, errors are damped whenever $n > x$; backward, they are amplified by $\prod n/x$, which for $x = 0.5$ and $n$ from 30 down to 1 is $30!/{0.5}^{29} \approx 1.4 \times 10^{41}$ in the worst case. The rule — recur in the direction in which the error multiplier is below one — is the content of Gautschi’s theory of minimal solutions \[20\].

**Legendre series and the generating function.** The partial sums $\sum_{l \leq L}^{}P_{l}(\mu)t^{l}$ converge to $\left( 1 - 2\mu t + t^{2} \right)^{- 1/2}$ geometrically, like $t^{L}$ (for $|\mu| < 1$); comparing them with the closed form (2.1) is an independent check of the recurrence that does not need any tabulated value.

**Neumann recurrence and its eigenvalue.** By the Perron–Frobenius theorem the non-negative matrix $cP^{T}$ has a dominant eigenvalue $\rho$ with a positive eigenvector. For large $n$, $f_{n} \propto \rho^{n}$ and therefore

$$\frac{T_{n + 1}}{T_{n}}\  \rightarrow \ \rho\left( cP^{T} \right),\quad\quad\sum_{n > N}^{}T_{n} \approx T_{N}\frac{\rho}{1 - \rho}. \tag{3.3}$$

The ratio of successive collision orders is an *eigenvalue* of the recurrence, and $\rho < 1$ is the condition for the series — and for source iteration, which sums it — to converge (compare $\rho_{SI} = c$ in an infinite medium, Eq. 2.9).

## 3.3 (c) Numerical schemes

1.  **Legendre check:** forward recurrence to $L$, partial generating-function sum, comparison with $\left( 1 - 2\mu t + t^{2} \right)^{- 1/2}$.
2.  $E_{n}$**:** $E_{1}$ by its power series ($x \leq 1$) or a continued fraction evaluated with the modified Lentz algorithm ($x > 1$); forward recurrence to $E_{30}$; backward recurrence from a value perturbed by $10^{- 10}$.
3.  **Skip-ahead:** square-and-multiply with the 24-bit-split modular product of Chapter 1, checked against $k$ single steps.
4.  **Neumann series:** Monte Carlo (beam on a slab, collision counter per history) and the collision-probability recurrence (3.1) with 200 flat-source regions and the escape probability $P_{i \rightarrow R} = \left\lbrack E_{3}\left( t_{i} \right) - E_{3}\left( t_{i} + \tau \right) \right\rbrack/(2\tau)$.

## 3.4 (d) Codes — Python 3 and Fortran 90

`rec_demo.py` and `rec_demo.f90` (Appendix C) implement the four modes `legendre`, `expint`, `skip`, `neumann`. The Fortran version shares `rng_mod.f90` with Chapter 1. The skip-ahead kernel:

```fortran
function skip_ahead(x0, kin) result(xk)        ! x_{n+k} = g^k x_n mod 2^48
  integer(i8), intent(in) :: x0, kin
  integer(i8) :: xk, gk, base, kq
  gk = 1_i8 ; base = G ; kq = kin
  do while (kq > 0)
     if (mod(kq, 2_i8) == 1) gk = mulmod48(gk, base)
     base = mulmod48(base, base) ; kq = kq/2
  end do
  xk = mulmod48(gk, x0)
end function skip_ahead
```

**Cross-check.** For every mode the two languages print identical digits: e.g. the 200 000-history Neumann table, the $E_{n}$ tables, and the skip-ahead result $x_{1000} = 78\, 021\, 279\, 959\, 517$ and $x_{10^{12}} = 28\, 772\, 838\, 068\, 541$.

### Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

{{CODE:python:../lecture_codes/code/rec/rec_demo.py}}

{{CODE:fortran:../lecture_codes/code/rec/rec_demo.f90}}

## 3.5 (e) Verification

**Legendre recurrence against its generating function** ($\mu = 0.7$, $t = 0.5$):

| $L$                                                                          | **5**                 | **10**                | **20**                | **40**                 | **60** |
|------------|------------|------------|------------|------------|------------|
| $|\sum_{l \leq L}^{}P_{l}t^{l} - \left( 1 - 2\mu t + t^{2} \right)^{- 1/2}|$ | $8.8 \times 10^{- 4}$ | $1.5 \times 10^{- 4}$ | $6.0 \times 10^{- 8}$ | $2.4 \times 10^{- 14}$ | 0      |

**Exponential integrals.** The forward values agree with SciPy’s `expn` to 15–16 significant figures for $x = 0.5$, 5 and 20 and all $n \leq 30$.

**Skip-ahead.** $10^{6}$ single steps take 0.30 s in Python; the jump takes $2 \times 10^{- 5}$ s and gives the identical state.

**Neumann series — Monte Carlo against the collision-probability recurrence** ($T = 2$ mfp, $c = 0.9$, $10^{6}$ histories, 200 regions):

| $n$           | **0**       | **1**       | **2**       | **3**       | **4**       | **5**       | **8**        | **10**       |
|--------|--------|--------|--------|--------|--------|--------|--------|--------|
| MC $T_{n}$    | 0.13477(34) | 0.05546(23) | 0.04400(21) | 0.03364(18) | 0.02480(16) | 0.01822(13) | 0.006732(82) | 0.003346(58) |
| CP recurrence | 0.135335    | 0.055362    | 0.043786    | 0.033470    | 0.024916    | 0.018209    | 0.006697     | 0.003362     |

The two families agree term by term. ($T_{0} = e^{- 2}$ exactly in the deterministic column.) The sum of the CP terms through $n = 40$ is 0.356504, against the $S_{256}$ transmission 0.356501 of Chapter 6 — the Neumann series and the discrete-ordinates solution are the same answer.

![Left: transmission by collision order, Monte Carlo against the deterministic recurrence; right: partial sums converging to the total transmission.](media/rId127.png){width=80%}

## 3.6 (f) Normalisation, eigen-structure, error and convergence

**The eigenvalue of the Neumann recurrence.** The ratio $T_{n + 1}/T_{n}$ at $n = 39$ is 0.704717, equal to the dominant eigenvalue of $cP^{T}$, $\rho = 0.704717$, computed independently by a dense eigen-solver. The series therefore converges geometrically with ratio 0.70; the tail after 40 collisions is $\approx T_{40}\rho/(1 - \rho) \approx 2 \times 10^{- 7}$. In an infinite medium $\rho = c$; leakage lowers it — the same spectral radius that governs source iteration.

**Error propagation in recurrences.** The figure below shows the relative error of $E_{n}(x)$ computed forward (solid) and backward from a value perturbed by $10^{- 10}$ (dashed). Forward is accurate to $10^{- 16}$ at all three arguments. Backward at $x = 0.5$ amplifies the $10^{- 10}$ start error to $10^{28}$ at $n = 1$; at $x = 20$ it is harmless ($< 10^{- 9}$), exactly as the multiplier $n/x$ predicts.

![Stability of the E_n recurrence: the direction of recursion decides the error.](media/rId131.png){width=80%}

**Normalisation.** In the Neumann comparison both columns are per incident neutron; the Monte Carlo tally of order $n$ is a Bernoulli score with variance $T_{n}\left( 1 - T_{n} \right)/N$, the error bars in the table.

## 3.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — recurring in the wrong direction.** Demonstrated above: backward recurrence for $E_{n}(0.5)$ loses all 16 digits and the result is wrong by 28 orders of magnitude, with no warning. The same happens to forward recurrence for Bessel functions $J_{n}(x)$ with $n > x$ (use Miller’s backward algorithm) \[20\].

**Pitfall 2 — overlapping random-number streams.** Running replicas with seeds 1, 2, 3, … of a multiplicative generator does *not* give independent streams; and seeds that differ only by being made odd collapse to the *same* stream — in our resonance study, seeds 1002 and 1003 produced identical results because the generator forces an even seed to the next odd number. Use skip-ahead strides (Chapter 6 uses $10^{9}$ numbers per replica).

**Pitfall 3 — a truncated series that looks converged.** Truncating the Neumann series after 10 collisions gives $\sum T_{n} = 0.3484$, 2.3% below the true 0.3565, although each term is accurate to six digits. Estimate the tail with Eq. (3.3).

**Pitfall 4 — the recurrence is right, the input is wrong.** While writing the Fortran code for Chapter 6, a reference value `4.539992976248485e-05` was passed on the command line into a 16-character buffer; Fortran silently truncated it to `4.53999297624848`, i.e. 4.54, and every confidence interval “failed”. Declare string buffers long enough and echo inputs.

**Key points to remember.** (1) Every algorithm in these notes is built on recurrences: random numbers, sweeps, special functions, collisions, energy marching. (2) Run a recurrence in the direction in which errors shrink; the wrong direction can destroy all digits. (3) Skip-ahead jumps the random-number recurrence by $10^{12}$ steps in 54 multiplications — independent streams for parallel runs. (4) The Neumann series of collisions is the same mathematics in both families: Monte Carlo samples it term by term, deterministic methods sum it by matrix recurrence; its convergence ratio is an eigenvalue.

## 3.8 (h) Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**3.1** Show that $( - x)^{n}/n!$ solves the homogeneous part of the $E_{n}$ recurrence and use it to explain why forward recurrence is stable for $n > x$.

**3.2** Prove that the cost of skip-ahead by $k$ is at most $2\lceil\log_{2}k\rceil$ modular multiplications. How many are needed for $k = 10^{12}$?

**3.3** Using Eq. (3.3), estimate how many collision orders must be summed to obtain the $T = 2$, $c = 0.9$ transmission to $10^{- 6}$.

**3.4** For an infinite medium, show that the Neumann series of the scalar flux from a unit isotropic source is $\phi = \sum c^{n}/\Sigma_{t} = 1/\Sigma_{a}$.

**3.5** Derive the Sturm-sequence recurrence $q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}$ from Gaussian elimination of $\mathbf{H} - \lambda\mathbf{I}$ and explain why the number of negative $q_{i}$ equals the number of eigenvalues below $\lambda$.

## References for Chapter 3

\[1\] Lewis & Miller (1984), Secs. 3-3, 5-3. \[2\] Kalos & Whitlock (2008), Ch. 9. \[9\] NIST DLMF §§8.19.12, 18.9.1, 18.9.13, 18.12.11. \[20\] Gautschi (1967).

# Chapter 4 — Resonance Absorption and Self-Shielding by Both Methods

> **In simple words.** At certain energies U-238 swallows neutrons enormously strongly — these are *resonances*. A neutron slowing down in a reactor must pass these energies without being captured; the probability that it survives is the **resonance escape probability** $p$. Because the resonance absorbs so strongly, the neutron population is *depleted* exactly where the absorber would act: the absorber shields itself (**self-shielding**). Heating the fuel broadens the resonance (Doppler effect), reduces the self-shielding and lowers $p$ — a natural safety feature of reactors.

Between about 1 eV and 10 keV the capture cross section of U-238 consists of sharp resonances whose peaks exceed the potential-scattering cross section by three orders of magnitude. How many neutrons survive slowing down through them — the **resonance escape probability** $p$ of the four-factor formula — is one of the most important numbers in thermal-reactor physics, and a perfect problem for comparing the two families: Monte Carlo follows neutrons through the resonance with continuous energy, while deterministic methods either solve the slowing-down equation on a fine energy grid or use the classical narrow- and wide-resonance approximations that underlie multigroup cross sections \[3, Ch. 8\].

## 4.1 (a) Theory and illustration

**Slowing down in an infinite medium.** For elastic scattering on a nucleus of mass number $A$, a neutron of energy $E\prime$ emerges uniformly distributed in $\lbrack\alpha E\prime,E\prime\rbrack$, $\alpha = (\frac{A - 1}{A + 1})^{2}$ ($\alpha = 0$ for hydrogen). The collision density $F(E) = \Sigma_{t}\phi$ then satisfies \[3, Eqs. 8-44, 8-99\]

$$F(E) = \sum_{j}^{}{\int_{E}^{E/\alpha_{j}}\frac{\Sigma_{s,j}(E\prime)}{\Sigma_{t}(E\prime)}}\,\frac{F(E\prime)\, dE\prime}{\left( 1 - \alpha_{j} \right)E\prime} + S(E),\quad\quad p = 1 - \int\frac{\Sigma_{\gamma}(E)}{\Sigma_{t}(E)}F(E)\, dE. \tag{4.1}$$

Without absorption and with hydrogen alone, $F = S_{0}/E$: the flux per unit lethargy is flat \[3, Eqs. 8-12, 8-13\]. A resonance depresses the flux where the cross section is large — **energy self-shielding** \[3, Fig. 8-3\]: the absorber partly hides itself from the neutrons.

**The single-level Breit–Wigner resonance.** For an isolated s-wave resonance at $E_{0}$ with neutron and radiative widths $\Gamma_{n}$, $\Gamma_{\gamma}$ ($\Gamma = \Gamma_{n} + \Gamma_{\gamma}$) \[3, Eq. 8-70\]:

$$\sigma_{\gamma}(E) = \sigma_{0}\frac{\Gamma_{\gamma}}{\Gamma}\sqrt{\frac{E_{0}}{E}}\mspace{6mu}\psi(x,\xi),\quad\quad\sigma_{n,r}(E) = \sigma_{0}\frac{\Gamma_{n}}{\Gamma}\psi(x,\xi),\quad\quad x = \frac{2\left( E - E_{0} \right)}{\Gamma}, \tag{4.2}$$

$$\psi(x,\xi) = \frac{\xi}{2\sqrt{\pi}}\int_{- \infty}^{\infty}\frac{\exp\left\lbrack - \xi^{2}(x - y)^{2}/4 \right\rbrack}{1 + y^{2}}\, dy,\quad\quad\xi = \frac{\Gamma}{\Delta},\quad\Delta = \sqrt{\frac{4E_{0}kT}{A}}, \tag{4.3}$$

with $\sigma_{0} = 2.6056 \times 10^{6}(\frac{A + 1}{A})^{2}\frac{g\Gamma_{n}}{E_{0}\Gamma}$ b ($E$ in eV). At $T = 0$, $\psi = 1/\left( 1 + x^{2} \right)$ (a Lorentzian); thermal motion of the absorber nuclei broadens it into a Voigt profile — **Doppler broadening** — lowering the peak but conserving the area. We use the U-238 resonance at $E_{0} = 6.674$ eV with $\Gamma_{n} = 1.476$ meV, $\Gamma_{\gamma} = 23.0$ meV, potential scattering $\sigma_{p} = 10.6$ b \[VERIFY these parameters against an evaluated data file such as ENDF/B-VIII.0\], giving $\sigma_{0} = 23\, 742$ b. Resonance–potential interference is neglected.

**The mixture.** One U-238 atom per $N_{H}/N_{U}$ hydrogen atoms; the *dilution* $\sigma_{d} = N_{H}\sigma_{H}/N_{U}$ (barns per absorber atom) measures how much moderator scattering accompanies each absorber. Source: neutrons born at 50 eV; a neutron that slows below 4 eV has escaped.

## 4.2 (b) Analytical schemes

**Narrow resonance (NR).** If the resonance is narrow compared with the energy lost in a collision with *any* nucleus, neutrons arrive from far above it, where $F \approx C/E$; Eq. (4.1) gives $\phi(E) \approx \frac{\sigma_{b}}{E\,\left( \sigma_{t}(E) \right)}$ with background $\sigma_{b} = \sigma_{d} + \sigma_{p}$ and \[3, Eqs. 8-100 to 8-104\]

$$p_{NR} = \exp\left\lbrack - \frac{I_{NR}}{\xi_{H}\sigma_{d} + \xi_{U}\sigma_{p}} \right\rbrack,\quad\quad I_{NR} = \int\frac{\sigma_{\gamma}\,\sigma_{b}}{\sigma_{\gamma} + \sigma_{n,r} + \sigma_{b}}\frac{dE}{E},\quad\quad\xi_{j} = 1 + \frac{\alpha_{j}\ln\alpha_{j}}{1 - \alpha_{j}}. \tag{4.4}$$

**Wide resonance / narrow resonance infinite mass (WR, NRIM).** If the resonance is wide compared with the energy lost in a collision with the *absorber* (practical width $\gg \left( 1 - \alpha_{U} \right)E_{0} \approx 0.11$ eV), the absorber behaves as infinitely heavy: its scattering does not change the energy, cancels from the balance, and \[3, Eqs. 8-105 to 8-109\]

$$p_{WR} = \exp\left\lbrack - \frac{I_{WR}}{\xi_{H}\sigma_{d}} \right\rbrack,\quad\quad I_{WR} = \int\frac{\sigma_{\gamma}\,\sigma_{d}}{\sigma_{\gamma} + \sigma_{d}}\frac{dE}{E}. \tag{4.5}$$

**Infinite dilution.** For $\sigma_{d} \rightarrow \infty$ both approximations give the unshielded resonance integral $I_{\infty} = \int\sigma_{\gamma}\, dE/E \approx \frac{\pi\sigma_{0}\Gamma_{\gamma}}{2E_{0}}$ \[3, Eqs. 8-72, 8-114\], which is independent of temperature because Doppler broadening conserves the area of $\psi$.

**Self-shielded group cross section (Bondarenko).** The capture cross section of a group $g$, weighted with the NR flux, is

$$\sigma_{\gamma,g}\left( \sigma_{0},T \right) = \frac{\int_{g}^{}\sigma_{\gamma}\phi_{NR}\, dE}{\int_{g}^{}\phi_{NR}\, dE},\quad\quad\phi_{NR} = \frac{1}{E\,\left\lbrack \sigma_{t}(E) + \sigma_{0} \right\rbrack}; \tag{4.6}$$

tabulated against the background $\sigma_{0}$ and $T$, these “Bondarenko tables” are how multigroup deterministic codes import resonance self-shielding.

**Deterministic solution of Eq. (4.1).** On a logarithmic grid $E_{i} = E_{s}e^{- i\Delta u}$ the integrals in (4.1) run only over *higher* energies, so $F_{i}$ follows from $F_{0},\ldots,F_{i - 1}$ plus the trapezoid half-weight of $F_{i}$ itself:

$$F_{i} = \frac{S_{1}\left( E_{i} \right) + \sum_{j}^{}\frac{1}{1 - \alpha_{j}}\left\lbrack C_{j}\left( E_{i - 1} \right) + \frac{1}{2}w_{i}g_{j}\left( E_{i - 1} \right) - C_{j}\left( E_{i}/\alpha_{j} \right) \right\rbrack}{1 - \frac{1}{2}w_{i}\sum_{j}^{}\frac{c_{j}\left( E_{i} \right)}{\left( 1 - \alpha_{j} \right)E_{i}}},\quad\quad g_{j} = \frac{c_{j}F}{E},\ C_{j}(E) = \int_{E}^{E_{s}}g_{j}\, dE\prime, \tag{4.7}$$

with $c_{j} = \Sigma_{s,j}/\Sigma_{t}$ and $S_{1}$ the first-collision source from the 50 eV neutrons. Equation (4.7) is a *recurrence in energy* (Chapter 3): no iteration is needed, because neutrons only lose energy.

## 4.3 (c) Numerical schemes

![Monte Carlo and deterministic schemes for resonance absorption (resonance.py / resonance.f90).](media/rId141.png){width=80%}

-   **Cross-section table:** 25 001 points, $\Delta u = 1.0 \times 10^{- 4}$ (about 37 points across the resonance width); $\psi$ by the trapezoid rule with 4001 points over $\pm 12/\xi$.
-   **Monte Carlo:** analog collision-by-collision slowing down, one random number for the collision type and one for the outgoing energy.
-   **Deterministic:** the recurrence (4.7), then $p = 1 - \int\left( \sigma_{\gamma}/\sigma_{t} \right)F\, dE$.
-   **NR, WR:** Eqs. (4.4)–(4.5) by the trapezoid rule in lethargy.

## 4.4 (d) Codes — Python 3 and Fortran 90

`resonance.py` / `resonance.f90` (Appendix C), arguments $\sigma_{d}$ \[b\], $T$ \[K\], number of histories. Both build the same table, run the three methods and print $p$; e.g. for $\sigma_{d} = 100$ b, $T = 300$ K, $10^{5}$ histories both print $p_{MC} = 0.91467 \pm 0.00088$, $p_{det} = 0.91537$, $p_{NR} = 0.91373$, $p_{WR} = 0.91540$.

### Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

{{CODE:python:../lecture_codes/code/res/resonance.py}}

{{CODE:fortran:../lecture_codes/code/res/resonance.f90}}

## 4.5 (e) Verification

**Convergence of the deterministic solution.** Halving and doubling the energy grid changes $p_{det}$ by less than $2 \times 10^{- 6}$ (12 501, 25 001 and 50 001 points: 0.967874, 0.967873, 0.967872 for $\sigma_{d} = 1000$ b, 300 K). It serves as the reference.

**Monte Carlo against the reference** ($10^{6}$ histories, Fortran):

| $T$ **(K)** | $\sigma_{d}$ **(b)** | **MC**      | **deterministic** | **NR**  | **WR**  |
|------------|------------|------------|------------|------------|------------|
| 0           | 10                   | 0.77902(41) | 0.77904           | 0.70187 | 0.77887 |
| 0           | 100                  | 0.91982(27) | 0.91953           | 0.91808 | 0.91955 |
| 0           | 1000                 | 0.97401(16) | 0.97405           | 0.97455 | 0.97391 |
| 300         | 10                   | 0.77763(42) | 0.77770           | 0.69875 | 0.77755 |
| 300         | 30                   | 0.85844(35) | 0.85819           | 0.84062 | 0.85824 |
| 300         | 100                  | 0.91562(28) | 0.91537           | 0.91373 | 0.91540 |
| 300         | 300                  | 0.94683(22) | 0.94679           | 0.94755 | 0.94672 |
| 300         | 1000                 | 0.96799(18) | 0.96787           | 0.96865 | 0.96774 |
| 300         | 3000                 | 0.98093(14) | 0.98095           | 0.98135 | 0.98084 |
| 1000        | 10                   | 0.77440(42) | 0.77444           | 0.69130 | 0.77432 |
| 1000        | 100                  | 0.90709(29) | 0.90676           | 0.90474 | 0.90679 |
| 1000        | 1000                 | 0.96038(20) | 0.96032           | 0.96136 | 0.96023 |

*Table 4.1 — Resonance escape probability by four methods.* Monte Carlo and the deterministic solution — two exact treatments of the same model — agree within $1.2\sigma$ in all eighteen cases computed (twelve shown).

**Area conservation.** The infinite-dilution resonance integral over 4–50 eV is 128.336, 128.343 and 128.361 b at 0, 300 and 1000 K: constant to 0.02%, while the peak capture cross section falls from 22 309 b to 7 078 b and 4 301 b.

![Doppler broadening of the 6.67 eV capture resonance.](media/rId146.png){width=80%}

## 4.6 (f) Normalisation, eigen-structure, error and convergence

**Normalisation.** All results are per source neutron; $p$ is a probability, so the Monte Carlo score is Bernoulli and $\sigma = \sqrt{p(1 - p)/N}$.

**Self-shielding seen directly.** The deterministic collision density, multiplied by $E$ and normalised above the resonance, shows the flux depression: deep and wide at $\sigma_{d} = 10$ b, almost absent at 1000 b.

![Energy self-shielding: the collision density in the resonance at three dilutions.](media/rId150.png){width=80%}

**Which approximation, when.** The figure and Table 4.1 reproduce the textbook rule \[3, Ch. 8 §II\]. For the low-lying 6.67 eV resonance the practical width at low dilution is far larger than the energy lost in a collision with U-238, so **WR is accurate** (error ≤ 0.0002 in $p$ at all dilutions here) while **NR is 10% wrong at** $\sigma_{d} = 10$ **b**; NR becomes accurate only when dilution makes the resonance effectively narrow. For high-lying, narrow resonances the ranking reverses.

![Absorption probability 1-p against dilution at 300 K: Monte Carlo, deterministic, NR and WR.](media/rId153.png){width=80%}

**Doppler coefficient.** Raising $T$ from 300 to 1000 K lowers $p$ at every dilution (e.g. 0.91537 → 0.90676 at 100 b): the broadened resonance is less self-shielded and absorbs more. This is the physical origin of the prompt negative fuel-temperature coefficient \[3, Eq. 8-115\].

**Bondarenko curves.** The NR-weighted group capture cross section (4–10 eV) rises from 3.8 b at $\sigma_{0} = 1$ b to 126–136 b at $10^{5}$ b; at $10^{5}$ b the curve has not yet reached infinite dilution (the 0 K peak, 22 300 b, is still a fifth of the background), which is why the high-$\sigma_{0}$ values still differ with temperature.

![Bondarenko self-shielding curves for the 4–10 eV group at three temperatures.](media/rId156.png){width=80%}

**Convergence.** Deterministic: second-order trapezoid in lethargy, already converged to $10^{- 6}$. Monte Carlo: $N^{- 1/2}$, $\sigma(p) = 1.6$–$4.2 \times 10^{- 4}$ for $10^{6}$ histories.

## 4.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — the wrong resonance approximation.** NR at $\sigma_{d} = 10$ b gives $p = 0.699$ instead of 0.778: an 8-point error in $p$, i.e. a 36% error in the absorption $1 - p$. In a lattice calculation this would be a reactivity error of several thousand pcm.

**Pitfall 2 — an energy grid that does not resolve the resonance.** The deterministic method needs $\Delta u \ll \Gamma/E_{0} = 0.0037$; with Doppler broadening the line widens, with $T = 0$ it is narrowest. A grid of a few hundred points would miss the peak entirely and *underestimate* absorption at high dilution and *misplace* the self-shielding at low dilution.

**Pitfall 3 — forgetting Doppler broadening.** Using 0 K cross sections at 1000 K overestimates $p$ by up to 0.015 (σ_d = 300 b: 0.95252 vs 0.93717; at 100 b, 0.91953 vs 0.90676) and removes the negative temperature feedback.

**Pitfall 4 — interference and overlapping resonances.** Our model neglects resonance–potential interference and treats one isolated resonance; real U-238 has hundreds of resonances that shadow one another, and multigroup data need corrections for resonance overlap and for spatial (heterogeneous) self-shielding in fuel pins \[3, Ch. 10\].

**Key points to remember.** (1) $p$ is computed exactly by Monte Carlo or by a deterministic slowing-down recurrence in energy — both agree. (2) NR and WR are approximations: WR suits wide, low-lying resonances and low dilution; NR suits high dilution. (3) Self-shielding is strongest at low dilution (little moderator per absorber). (4) Doppler broadening conserves the resonance area but reduces shielding, so $p$ decreases with temperature — a negative feedback. (5) Multigroup codes import all this through Bondarenko self-shielding tables.

## 4.8 (h) Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**4.1** Show that without absorption, $F(E) = S_{0}/E$ satisfies Eq. (4.1) for hydrogen, and that the flux per unit lethargy is constant.

**4.2** Prove that $\int_{- \infty}^{\infty}\psi(x,\xi)\, dx = \pi$ for every $\xi$ (area conservation) and derive $I_{\infty} \approx \pi\sigma_{0}\Gamma_{\gamma}/\left( 2E_{0} \right)$. Evaluate it for our parameters and compare with 128.3 b computed over 4–50 eV.

**4.3** Compute the practical width $\Gamma_{p} = \Gamma\sqrt{\sigma_{0}/\sigma_{b}}$ for $\sigma_{d} = 10$ and 1000 b ($\sigma_{b} = \sigma_{d} + \sigma_{p}$) and compare with the energy loss $\left( 1 - \alpha_{U} \right)E_{0}$ and $\left( 1 - \alpha_{H} \right)E_{0}$. Which approximation should be used in each case?

**4.4** Explain why the Monte Carlo and deterministic results of Table 4.1 must agree, while NR and WR need not, and estimate how many histories would be needed to resolve the 0.0002 difference between WR and the deterministic result at $\sigma_{d} = 10$ b.

**4.5** Using Table 4.1, compute the Doppler coefficient $\frac{1}{p}\frac{dp}{dT}$ between 300 and 1000 K at $\sigma_{d} = 100$ b.

## References for Chapter 4

\[3\] Duderstadt & Hamilton (1976), Ch. 8 §I (Eqs. 8-4 to 8-13, 8-32, 8-33, 8-44), §II (Eqs. 8-68, 8-70, 8-72, 8-99 to 8-115, Fig. 8-3), Ch. 10. \[9\] NIST DLMF §7.19 (Voigt functions). \[19\] SCALE manual (resonance self-shielding modules).

# Chapter 5 — Recursive and Iterative Algorithms: Power, Wielandt, Krylov and Markov Chains

> **In simple words.** Most calculations are *repeated until nothing changes*: recompute the fission source until it settles, re-sweep the flux until it settles, take Metropolis steps until the averages settle. How fast “settling” happens is set by one number — the ratio of the second-largest to the largest eigenvalue. When that ratio is close to 1, plain iteration crawls; the art is to change the iteration so that the ratio becomes small (Wielandt shift, DSA, GMRES), or, in Monte Carlo, to choose steps so that successive samples forget each other quickly.

Both families reach their answers by iterating a map until it stops changing: the power iteration of a $k$-calculation (deterministic and Monte Carlo), the source iteration of the within-group problem, and the Markov chain of Metropolis sampling. This chapter treats each as a recursion $x^{(n + 1)} = \mathcal{M}\left( x^{(n)} \right)$, derives its convergence rate from the eigenvalues of $\mathcal{M}$, and shows how to accelerate it.

## 5.1 (a) Theory and illustration

**Linear stationary iteration.** For $x^{(n + 1)} = Mx^{(n)} + b$ the error obeys $e^{(n + 1)} = Me^{(n)}$, so $\parallel e^{(n)} \parallel \sim \rho(M)^{n}$, with $\rho$ the spectral radius. The number of iterations to reduce the error by a factor $\epsilon$ is $\ln\epsilon/\ln\rho$ — for $\rho = 0.999$ and $\epsilon = 10^{- 8}$, about 18 400.

**Three accelerations, one idea.** Each replaces the slow eigen-components of $M$ by something that removes them:

| **Method**              | **Family**     | **What it does**                                                  | **Effect on the convergence rate**                                                                  |
|------------------|------------------|------------------|------------------|
| Wielandt shift          | det. (also MC) | iterate $\left( A - F/k_{e} \right)^{- 1}F$ instead of $A^{- 1}F$ | DR $= \frac{k_{1}}{k_{0}}\  \rightarrow \ \frac{1/k_{0} - 1/k_{e}}{1/k_{1} - 1/k_{e}}$              |
| DSA (Ch. 2)             | det.           | diffusion solve corrects the flat error modes                     | $\rho = c\  \rightarrow \ \rho \leq 0.2247c$ \[8\]                                                  |
| Krylov (GMRES)          | det.           | finds the best combination of $r,Kr,K^{2}r,\ldots$                | iterations $\sim \sqrt{\kappa}$-like instead of $1/(1 - \rho)$; no diffusion operator needed \[21\] |
| Optimal Metropolis step | MC             | balances acceptance against step length                           | minimises the integrated autocorrelation time $\tau_{int}$                                          |

![Iteration schemes as recursions, and the convergence test that must accompany them.](media/rId164.png){width=80%}

**Markov chains as recursions.** The Metropolis walker of Chapter 1 is a recursion $\mathbf{r}^{(n + 1)} = \mathcal{M}\left( \mathbf{r}^{(n)},\xi_{n} \right)$ whose transition kernel $\mathcal{K}$ has the target $|\psi|^{2}$ as eigenfunction with eigenvalue 1. The second eigenvalue $\lambda_{2}$ of $\mathcal{K}$ sets the correlation between successive samples, $corr\left( E_{n},E_{n + t} \right) \sim \lambda_{2}^{t}$, and the **integrated autocorrelation time** \[24\]

$$\tau_{int} = \frac{1}{2} + \sum_{t = 1}^{\infty}\rho(t),\quad\quad\sigma^{2}\left( \bar{E} \right) = \frac{2\tau_{int}}{N}\operatorname{Var}(E),\quad\quad N_{eff} = \frac{N}{2\tau_{int}}, \tag{5.1}$$

measures how many steps make one independent sample. It is the Monte Carlo counterpart of $1/(1 - \rho)$ for a deterministic iteration, and it explains the blocking plateau of Chapter 1.

## 5.2 (b) Analytical schemes

**Wielandt shift.** Starting from $A\phi = \frac{1}{k}F\phi$ and subtracting $\frac{1}{k_{e}}F\phi$ from both sides,

$$\left( A - \frac{1}{k_{e}}F \right)\phi = \left( \frac{1}{k} - \frac{1}{k_{e}} \right)F\phi. \tag{5.2}$$

Power iteration on (5.2) converges to the eigenvalue $\mu = 1/k - 1/k_{e}$ of smallest modulus of the shifted problem; its dominance ratio is

$${DR}_{W} = \frac{1/k_{0} - 1/k_{e}}{1/k_{1} - 1/k_{e}} \ll \frac{k_{1}}{k_{0}}\quad\text{when }k_{e} \gtrsim k_{0}. \tag{5.3}$$

The price is a shifted operator that becomes nearly singular as $k_{e} \rightarrow k_{0}$ (and indefinite if $k_{e} < k_{0}$): the inner solves get harder. Our code updates $k_{e} = k^{(n)} + \delta$ with $\delta = 0.05$, so ${DR}_{W}$ shrinks as $k^{(n)}$ converges. In Monte Carlo, Wielandt’s method generates part of the next generation within the current one and reduces the generation-to-generation correlation of Chapter 1 at the cost of longer histories.

**GMRES.** For $(I - K)\phi = b$ ($K$ = one transport sweep of the scattering source), GMRES($m$) builds an orthonormal basis $V_{m}$ of the Krylov space $\mathcal{K}_{m} = span\{ r_{0},(I - K)r_{0},\ldots\}$ by Arnoldi’s process, $\,(I - K)V_{m} = V_{m + 1}{\bar{H}}_{m}$, and chooses $\phi_{m} = \phi_{0} + V_{m}y$ minimising $\parallel b - (I - K)\phi_{m} \parallel_{2} = \parallel \beta e_{1} - {\bar{H}}_{m}y \parallel_{2}$, solved with Givens rotations \[21\]. Each iteration costs one sweep — exactly like source iteration — but the residual is minimised over the whole Krylov space rather than following the dominant eigenvector.

## 5.3 (c) Numerical schemes

-   **Wielandt:** one-group diffusion (Chapter 2 discretisation), Ua material, half-slab of thickness $a$, 400 cells; tridiagonal solve of $\left( A - F/k_{e} \right)$ each outer; stop at $|\Delta k| < 10^{- 10}$.
-   **GMRES(**$m$**=20):** restarted, modified Gram–Schmidt, Givens rotations, stop at $\parallel r \parallel < 10^{- 8} \parallel b \parallel$; the same $S_{8}$ diamond-difference sweep as Chapter 2 (100 mfp slab, 1000 cells); compared with source iteration (stop when successive iterates differ by $< 10^{- 8}$ relative) and with DSA.
-   **Autocorrelation:** Metropolis chain for hydrogen ($\alpha = 0.9$), $2 \times 10^{5}$ steps after 10 000 equilibration steps; $\tau_{int}$ by Sokal’s automatic window (stop the sum at $t \geq 6\tau_{int}$) \[24\].

## 5.4 (d) Codes — Python 3 and Fortran 90

`iter_demo.py` and `iter_demo.f90` (Appendix C), modes `wielandt`, `gmres`, `autocorr`. The Fortran GMRES core:

```fortran
do j = 1, m
   call applyA(V(:,j), wv) ; sweeps = sweeps + 1          ! one transport sweep
   do i = 1, j                                            ! modified Gram-Schmidt
      H(i,j) = sum(wv*V(:,i)) ; wv = wv - H(i,j)*V(:,i)
   end do
   H(j+1,j) = sqrt(sum(wv*wv)) ; V(:,j+1) = wv/H(j+1,j)
   do i = 1, j - 1                                        ! previous Givens rotations
      tq = cs(i)*H(i,j) + sn(i)*H(i+1,j)
      H(i+1,j) = -sn(i)*H(i,j) + cs(i)*H(i+1,j) ; H(i,j) = tq
   end do
   den = hypot(H(j,j), H(j+1,j)) ; cs(j) = H(j,j)/den ; sn(j) = H(j+1,j)/den
   H(j,j) = den ; H(j+1,j) = 0.0_dp
   gv(j+1) = -sn(j)*gv(j) ; gv(j) = cs(j)*gv(j)           ! |gv(j+1)| = residual norm
   if (abs(gv(j+1)) < 1.0e-8_dp*bnorm) exit
end do
```

**Cross-check.** Python and Fortran give identical iteration counts and printed values (e.g. Wielandt 86/10 iterations at $a = 30$ cm, $k = 2.1816218179$; GMRES 414 sweeps, $\phi_{mid} = 875.926700$; $\tau_{int} = 10.24$ at $\delta = 1$).

### Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

{{CODE:python:../lecture_codes/code/iter/iter_demo.py}}

{{CODE:fortran:../lecture_codes/code/iter/iter_demo.f90}}

## 5.5 (e) Verification

**Same eigenvalue, fewer iterations.** Wielandt and power iteration converge to the same $k$ (to $4 \times 10^{- 10}$):

| **half-thickness** $a$ **(cm)** | **dominance ratio** $k_{1}/k_{0}$ | **power iterations** | **Wielandt iterations** | $k$          |
|---------------|---------------|---------------|---------------|---------------|
| 10                              | 0.393                             | 24                   | 8                       | 1.8389304039 |
| 30                              | 0.804                             | 86                   | 10                      | 2.1816218179 |
| 100                             | 0.976                             | 585                  | 28                      | 2.2430706374 |

*Table 5.1 — Wielandt shift (*$k_{e} = k^{(n)} + 0.05$*) against power iteration.* The power-iteration count grows like $1/(1 - DR)$; the Wielandt count hardly changes.

![Convergence history for a=100 cm: power iteration against Wielandt shift.](media/rId171.png){width=80%}

**Within-group solvers** ($S_{8}$, 100 mfp, 1000 cells, uniform source):

| $c$   | **SI sweeps** | $\phi_{mid}$ **(SI)** | **GMRES(20) sweeps** | $\phi_{mid}$ **(GMRES)** | **DSA iterations** |
|------------|------------|------------|------------|------------|------------|
| 0.9   | 154           | 9.999999              | 30                   | 10.000000                | 10                 |
| 0.99  | 1356          | 99.968146             | 100                  | 99.968241                | 10                 |
| 0.999 | 9005          | 875.920088            | 414                  | 875.926700               | 10                 |

*Table 5.2 — Source iteration, GMRES and DSA.* At the slab centre the infinite-medium value $\phi = 1/(1 - c)$ is reached for $c = 0.9$ (10.0). GMRES needs 5–22 times fewer sweeps than SI; DSA, which adds a diffusion solve per sweep, is the fastest — and the two accelerations can be combined (DSA-preconditioned GMRES).

## 5.6 (f) Error, eigen-structure and convergence

**Iteration error from the spectral radius.** At $c = 0.999$, SI stopped when successive iterates differed by $10^{- 8}$ relative, but its answer differs from GMRES by $6.6 \times 10^{- 3}$ — exactly the predicted $\delta\rho/(1 - \rho) = 10^{- 8} \times 875.9 \times 0.999/0.001 \approx 8.8 \times 10^{- 3}$. The GMRES residual criterion bounds the true error because it measures $b - (I - K)\phi$, not the step size.

**Autocorrelation time against step size.** For the VMC chain the integrated autocorrelation time is minimal, $\tau_{int} \approx 6$, at $\delta \approx 2$ bohr with acceptance 0.61; too small steps ($\delta = 0.1$: acceptance 0.98) give $\tau_{int} = 443$, too large ($\delta = 8$: acceptance 0.12) give 67. The commonly quoted target “acceptance ≈ 0.5” is near the optimum here.

| $\delta$ **(bohr)** | **0.1** | **0.2** | **0.5** | **1** | **2** | **3** | **4** | **6** | **8** |
|--------|--------|--------|--------|--------|--------|--------|--------|--------|--------|
| acceptance          | 0.98    | 0.96    | 0.89    | 0.79  | 0.61  | 0.46  | 0.35  | 0.20  | 0.12  |
| $\tau_{int}$        | 443     | 182     | 26.8    | 10.6  | 6.1   | 7.3   | 10.8  | 33.8  | 67.2  |

![Integrated autocorrelation time of the Metropolis chain against step size (labels: acceptance ratio).](media/rId175.png){width=80%}

At $\delta = 1$, $N = 10^{5}$: naive error $2.9 \times 10^{- 4}$, $\tau_{int} = 10.2$, $N_{eff} = 4882$, corrected error $1.30 \times 10^{- 3}$ — consistent with the blocking plateau of Chapter 1.

## 5.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — stopping on the step size.** Shown in Table 5.2: a slow iteration’s step is tiny long before its error is. Always estimate $\rho$ and use $\delta\rho/(1 - \rho)$, or a residual.

**Pitfall 2 — a Wielandt shift below the eigenvalue.** If $k_{e} < k_{0}$, $A - F/k_{e}$ is indefinite and the iteration converges to the wrong mode or diverges. Keep $k_{e}$ above the current estimate and do not let $\delta$ shrink too fast.

**Pitfall 3 — GMRES restarts.** Restarting too often ($m$ small) can stall GMRES on problems with clustered eigenvalues near 1; increase $m$ or precondition (DSA).

**Pitfall 4 — “efficient-looking” Metropolis.** A high acceptance ratio feels safe but means tiny steps and huge $\tau_{int}$ (443 at 98% acceptance). Report $\tau_{int}$ or a blocking analysis, never just the acceptance.

**Key points to remember.** (1) An iteration converges like $\rho^{n}$; the number of iterations grows like $1/(1 - \rho)$. (2) Wielandt shifting cut 585 outer iterations to 28; GMRES cut 9005 sweeps to 414; DSA needs about 10 whatever $c$. (3) Never stop on a small *step* alone: estimate the remaining error as $\delta\rho/(1 - \rho)$ or use the residual. (4) For Markov chains report the integrated autocorrelation time $\tau_{int}$; a high acceptance ratio is not a sign of efficiency.

## 5.8 (h) Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**5.1** Using Eq. (5.3), compute ${DR}_{W}$ for $a = 100$ cm with $k_{0} = 2.24307$, $k_{1} = 0.976\, k_{0}$ and $k_{e} = k_{0} + 0.05$. How many iterations should a factor $10^{- 10}$ take? Compare with Table 5.1.

**5.2** Show that one GMRES iteration minimises the residual over $span\{ r_{0}\}$ and that GMRES never needs more iterations than the number of distinct eigenvalues of $I - K$ (in exact arithmetic).

**5.3** For an AR(1) process $X_{n + 1} = \lambda X_{n} + \epsilon_{n}$, show that $\tau_{int} = \frac{1}{2}\frac{1 + \lambda}{1 - \lambda}$, and relate this to the blocking plateau.

**5.4** Explain why DSA needs only 10 iterations for every $c$ in Table 5.2, using Eq. (2.10).

## References for Chapter 5

\[1\] Lewis & Miller (1984), Secs. 2-4, 3-5. \[2\] Kalos & Whitlock (2008), Sec. 3.7. \[8\] Adams & Larsen (2002). \[21\] Saad & Schultz (1986). \[24\] Sokal (1997).

# Chapter 6 — Convergence Theory for Both Families

> **In simple words.** “Converged” means three different things. A *discretised* answer converges when making the mesh finer stops changing it — but only if the scheme is **stable**. An *iteration* converges when the remaining error is small — not merely the last step. A *Monte Carlo* answer converges when the error bar is honest — which we can test by repeating the calculation many times and checking that the true value falls inside the bar about 68% of the time.

Chapters 1–5 measured convergence orders case by case. This chapter states the theory behind them in one place — what “converges” means for a discretisation, an iteration and a statistical estimate — and tests the two assumptions that are most often violated in practice: *stability* of a discretisation and *validity of the error bar* of a Monte Carlo tally.

## 6.1 (a) Theory and illustration

**Three kinds of convergence.**

| **Kind**       | **Quantity**                               | **Converges if**                       | **Rate**                | **Test**                               |
|---------------|---------------|---------------|---------------|---------------|
| Discretisation | $u_{h} \rightarrow u$ as $h \rightarrow 0$ | consistent **and** stable (Lax) \[23\] | $O\left( h^{p} \right)$ | observed order, Richardson, GCI \[22\] |
| Iteration      | $x^{(n)} \rightarrow x_{h}$                | $\rho(M) < 1$                          | $\rho^{n}$              | spectral radius, residual (Ch. 5)      |
| Statistical    | ${\bar{G}}_{N} \rightarrow G$              | finite variance (CLT)                  | $N^{- 1/2}$             | coverage, VOV, FOM stability           |

A complete calculation has all three: a Monte Carlo $k$-eigenvalue run has statistical error, an iteration (source convergence) and — with multigroup data — a discretisation in energy; an $S_{N}$ result has discretisation and iteration error. Each must be shown to be small.

**Lax equivalence theorem** \[23\]. For a well-posed linear problem and a consistent discretisation, stability is necessary and sufficient for convergence. *Consistency* (the scheme reproduces the equation as $h \rightarrow 0$) is easy to check by Taylor expansion; *stability* (errors are not amplified without bound) is the condition that fails in practice.

**Central limit theorem and its fine print.** ${\bar{G}}_{N}$ is asymptotically normal with $\sigma/\sqrt{N}$ *if* the score has a finite variance and *if* $N$ is large enough that the sample has explored the tail of the score distribution. The Berry–Esseen bound makes “large enough” quantitative: the error of the normal approximation is at most $C\, E|g - G|^{3}/\left( \sigma^{3}\sqrt{N} \right)$ — large for skewed, rare-event scores. Two diagnostics follow (both used by MCNP):

$$R = \frac{s_{\bar{G}}}{\bar{G}},\quad\quad VOV = \frac{\sum\left( g_{i} - \bar{g} \right)^{4}}{\lbrack\sum\left( g_{i} - \bar{g} \right)^{2}\rbrack^{2}} - \frac{1}{N}, \tag{6.1}$$

the relative error and the relative variance of the variance; an error bar is trustworthy only if $R \lesssim 0.05$–$0.1$, $VOV < 0.1$, and both fall as $1/N$.

## 6.2 (b) Analytical schemes

**Consistency and stability of three streaming schemes.** For $\mu\psi\prime + \psi = 0$ on cells of optical width $\tau$, writing $r = \tau/\mu$,

$$\text{explicit Euler: }\psi_{i + 1} = (1 - r)\psi_{i},\quad\quad\text{implicit (step): }\psi_{i + 1} = \frac{\psi_{i}}{1 + r},\quad\quad\text{diamond: }\psi_{i + 1} = \frac{1 - r/2}{1 + r/2}\psi_{i}. \tag{6.2}$$

All three are consistent with $e^{- r}$ (truncation errors $O\left( r^{2} \right)$, $O\left( r^{2} \right)$, $O\left( r^{3} \right)$ per cell, i.e. orders 1, 1, 2). Stability requires the amplification factor to have modulus $\leq 1$: implicit and diamond satisfy this for every $r$ (A-stable); explicit Euler only for $r \leq 2$. By Lax, explicit Euler converges only once the mesh is fine enough — and gives nonsense before that.

**Richardson extrapolation and the grid convergence index.** With results $u_{1},u_{2},u_{3}$ on meshes refined by a factor 2, the observed order is $p = \log_{2}\frac{u_{3} - u_{2}}{u_{2} - u_{1}}$, the extrapolated value $u_{\infty} \approx u_{1} + \frac{u_{1} - u_{2}}{2^{p} - 1}$, and Roache’s grid convergence index \[22\]

$$GCI = F_{s}\frac{\left| \left( u_{1} - u_{2} \right)/u_{1} \right|}{2^{p} - 1},\quad\quad F_{s} = 1.25\ \text{(three meshes)}, \tag{6.3}$$

is a conservative relative error band for $u_{1}$.

**Coverage.** If the CLT holds, the interval $\bar{G} \pm \sigma$ contains $G$ with probability 0.683 and $\bar{G} \pm 2\sigma$ with 0.954. Measuring these frequencies over many independent replicas is the most direct test of a Monte Carlo error bar.

## 6.3 (c) Numerical schemes

-   **Stability study:** exit flux of a pure absorber, $T = 4$, $\mu = 0.5$ (exact $e^{- 8} = 3.354626 \times 10^{- 4}$), 1 to 256 cells, three schemes (6.2).
-   **Coverage study:** $R$ replicas of the beam-transmission problem, each with its own random-number stream obtained by skip-ahead ($10^{9}$ numbers per replica, Chapter 3); reference values exact ($e^{- T}$) or from $S_{256}$ with 4000–8000 cells (0.356501 for $T = 2$, $c = 0.9$; 0.076650 for $T = 5$, $c = 0.9$).
-   **GCI:** the three finest $S_{16}$ meshes of Chapter 2.

Codes: `conv_demo.py` / `conv_demo.f90` (Appendix C), modes `coverage` and `stability`; identical output in both languages.

## 6.4 (d)–(e) Results and verification

**Lax equivalence demonstrated** (exit flux, exact $3.3546 \times 10^{- 4}$):

| **cells** | $\tau$ | **explicit Euler**     | **implicit (step)**    | **diamond difference**  |
|---------------|---------------|---------------|---------------|---------------|
| 1         | 4.0    | −7.0                   | 0.111                  | −0.600                  |
| 2         | 2.0    | +9.0                   | 0.0400                 | 0.111                   |
| 4         | 1.0    | 1.0                    | 0.0123                 | 0.0                     |
| 8         | 0.5    | 0.0                    | $3.91 \times 10^{- 3}$ | $1.52 \times 10^{- 4}$  |
| 32        | 0.125  | $1.00 \times 10^{- 4}$ | $7.92 \times 10^{- 4}$ | $3.22 \times 10^{- 4}$  |
| 256       | 0.0156 | $2.95 \times 10^{- 4}$ | $3.79 \times 10^{- 4}$ | $3.352 \times 10^{- 4}$ |

*Table 6.1 — Consistent schemes, different stability.* Explicit Euler gives −7, +9 and 1 for coarse cells ($r > 2$, unstable) and converges only once $r < 2$; the implicit scheme is stable but first order (still 13% high at 256 cells); diamond difference is stable and second order but *oscillates* (negative at one cell, zero at four) — the negative-flux pitfall of Chapter 2.

![Lax equivalence: consistency plus stability gives convergence; the shaded region is where explicit Euler is unstable.](media/rId186.png){width=80%}

**Do Monte Carlo error bars mean what they say?** (1000 replicas each; Fortran and Python identical):

| **problem**                          | $N$ **per replica** | $P\left( |err| < 1\sigma \right)$ | $P\left( |err| < 2\sigma \right)$ | **mean** $R$ | **mean VOV** | **zero-score replicas** |
|-----------|-----------|-----------|-----------|-----------|-----------|-----------|
| $T = 2$, $c = 0$, analog             | 1000                | 0.690                             | 0.962                             | 0.080        | 0.005        | 0                       |
| $T = 2$, $c = 0.9$, analog           | 1000                | 0.680                             | 0.943                             | 0.043        | 0.0004       | 0                       |
| $T = 5$, $c = 0.9$, analog           | 1000                | 0.660                             | 0.954                             | 0.111        | 0.010        | 0                       |
| $T = 5$, $c = 0.9$, implicit capture | 1000                | 0.682                             | 0.950                             | 0.077        | 0.010        | 0                       |
| $T = 10$, $c = 0$, analog            | 2000                | **0.096**                         | **0.100**                         | 0.99         | **0.98**     | **0.90**                |
| *theory (normal)*                    |                     | *0.683*                           | *0.954*                           |              |              |                         |

*Table 6.2 — Coverage of Monte Carlo confidence intervals.* For well-sampled tallies the quoted intervals have exactly the advertised coverage. In the deep-penetration case 90% of the replicas score nothing and report $0 \pm 0$; the interval covers the truth in only 10% of replicas, and the diagnostics flag it: $R \approx 1$ and VOV $\approx 1$, far above the 0.1 limits.

**Grid convergence index of the** $S_{N}$ **eigenvalue.** From the three finest meshes of Chapter 2 (Ua-1-0-SL, $S_{16}$-DG): $p = 1.97$, $GCI = 1.8 \times 10^{- 7}$ on $k = 1.00000061$; the true discretisation error relative to the Richardson value is $1.4 \times 10^{- 7}$ — inside the GCI band.

### Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

{{CODE:python:../lecture_codes/code/conv/conv_demo.py}}

{{CODE:fortran:../lecture_codes/code/conv/conv_demo.f90}}

## 6.5 (f) Summary of observed orders in these notes

| **Method**                          | **Quantity**      | **Theory**                  | **Observed**                                                     | **Chapter** |
|---------------|---------------|---------------|---------------|---------------|
| Monte Carlo (any estimator)         | RMS error vs $N$  | −1/2                        | −0.493                                                           | 1           |
| Diamond difference ($S_{N}$)        | $k$ vs $h$        | 2                           | 1.995–2.002                                                      | 2           |
| Gauss–Legendre $S_{N}$, vacuum slab | $k$ vs $N$        | algebraic                   | −2.10                                                            | 2           |
| Double-Gauss $S_{N}$                | $k$ vs $N$        | spectral-like               | $10^{- 2} \rightarrow 5 \times 10^{- 7}$ from $S_{4}$ to $S_{8}$ | 2           |
| Finite-volume diffusion             | $k$ vs $h$        | 2                           | 2.000                                                            | 2           |
| Collision probability (flat source) | $k$ vs $h$        | 2                           | ≈ 2                                                              | 2           |
| Finite differences, hydrogen        | $E_{n}$ vs $h$    | 2                           | 1.999                                                            | 2           |
| Numerov, hydrogen (series start)    | $E_{1}$ vs $h$    | 4                           | 3.997                                                            | App. B      |
| Numerov, naive start                | $E_{1}$ vs $h$    | \(4\)                       | 1.97                                                             | App. B      |
| Source iteration                    | error per sweep   | $\rho = c$                  | $\rho = c$ to 4 digits                                           | 2           |
| DSA                                 | error per sweep   | $\rho \leq 0.2247c$         | 0.079–0.197                                                      | 2           |
| Power iteration                     | error per outer   | DR                          | $\propto 1/(1 - DR)$ iterations                                  | 5           |
| Neumann series                      | $T_{n + 1}/T_{n}$ | $\rho\left( cP^{T} \right)$ | 0.704717 = 0.704717                                              | 3           |
| Deterministic slowing down          | $p$ vs $\Delta u$ | 2                           | converged to $10^{- 6}$                                          | 4           |

*Table 6.3 — Every convergence claim in the notes, theory against measurement.*

## 6.6 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — convergence to the wrong answer.** Finite-volume diffusion converges with perfect order 2 to $k = 0.9072$ for a slab whose true $k$ is 1 (Chapter 2). Convergence verifies the *solution of the equations*, never the *equations themselves* (validation).

**Pitfall 2 — “converged” because unstable schemes have not yet been refined.** Table 6.1, explicit Euler: two coarse meshes give −7 and +9; a student who compares them concludes nothing converges, but one who compares 4 and 8 cells sees 1.0 and 0.0 and may believe the answer is 0.

**Pitfall 3 — a zero result with zero error.** Table 6.2, last row: most replicas report $0 \pm 0$. A tally with no scores is not a measurement of zero; it is the absence of a measurement.

**Pitfall 4 — false iterative convergence.** Chapter 5: a step of $10^{- 8}$ hid an error of $7 \times 10^{- 3}$.

**Pitfall 5 — correlated samples.** Chapter 1: local tallies in a high-DR system have error bars 7.8 times too small; coverage would be far below 68%.

**Key points to remember.** (1) Lax: consistency + stability = convergence; an unstable scheme can give −7 and +9 for an answer of 0.0003. (2) Measure the observed order and use Richardson/GCI to estimate discretisation error. (3) Monte Carlo error bars are honest for well-sampled tallies (68%/95% coverage) and dishonest for rare events (10% coverage) — check $R$, VOV and the number of non-zero scores. (4) Converging is not validating: a converged diffusion answer can be 9% wrong.

## 6.7 (h) Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**6.1** Show that the truncation error of diamond difference per cell is $r^{3}/12$ and that of the step scheme $r^{2}/2$, and hence derive the global orders 2 and 1.

**6.2** For a Bernoulli score with $p \ll 1$, show that $R \approx 1/\sqrt{Np}$ and $VOV \approx 1/(Np)$. For $p = e^{- 10}$ and $N = 2000$, compute both and compare with Table 6.2.

**6.3** Compute the GCI for the diffusion eigenvalue from the meshes 80, 160, 320 cells of Chapter 2 and check whether the exact diffusion eigenvalue lies inside the band.

**6.4** Explain why coverage of 1σ intervals is 0.66–0.69 rather than exactly 0.683 in Table 6.2 (sampling error of a frequency over 1000 replicas).

## References for Chapter 6

\[2\] Kalos & Whitlock (2008), Secs. 2.6–2.8. \[4\] Lux & Koblinger (1991), Ch. 7. \[22\] Roache (1994). \[23\] Lax & Richtmyer (1956). \[18\] MCNP6.2 manual (tally statistical checks).

# Chapter 7 — Production Codes: Two Classic Problems in OpenMC, MCNP, Geant4 and SCALE

## 7.0 Getting to know the four codes — an introduction for beginners

**In simple words.** All four programs do what our small Monte Carlo codes of Chapter 1 do: follow neutrons one by one, from birth to death, and count what we ask them to count. What changes is the scale: real 3-D geometry, real materials, continuous-energy nuclear data for hundreds of nuclides, and tested statistics. Each program has a different way of *describing* the problem to it:

|                 | **Geant4**                                     | **MCNP6**                          | **OpenMC**                                 | **SCALE**                                                 |
|---------------|---------------|---------------|---------------|---------------|
| What it is      | C++ **toolkit**: you write a program           | ready program, text **input deck** | ready program, **Python** builds the input | **package** of sequences (MC and deterministic)           |
| Main use        | detectors, medical, space, high-energy physics | criticality, shielding, detectors  | reactor physics, criticality, depletion    | criticality safety, shielding, reactor physics, licensing |
| Licence         | free, open source                              | export-controlled (RSICC)          | free, open source                          | export-controlled (RSICC / ORNL)                          |
| Nuclear data    | G4NDL (from evaluated files)                   | ACE tables (`.80c` …)              | HDF5 libraries                             | AMPX libraries (CE and multigroup)                        |
| $k$-eigenvalue  | no (fixed source only)                         | yes (`KCODE`)                      | yes (`eigenvalue` mode)                    | yes (CSAS / KENO, Shift)                                  |
| You run it with | `./myapp run.mac`                              | `mcnp6 i=input`                    | `openmc` or `model.run()`                  | `scalerte input.inp` or Fulcrum                           |

### 7.0.1 Geant4

**What it is.** Geant4 is a C++ library, not a ready-made program \[15\], \[25\]. You write a small application: you describe the geometry and materials, choose a physics list, define the source, and decide what to score. The toolkit does all the transport. Geant4 does not provide default behaviour for the mandatory user classes; the run manager checks that they exist when the run is initialised and started \[25\].

**How to install and build.** Install Geant4 (version 11 or later) with its data sets, including the neutron data G4NDL (CMake option `GEANT4_INSTALL_DATA=ON`), then build your application with CMake:

```bash
mkdir build && cd build
cmake ..            # finds Geant4 through Geant4Config.cmake
make -j4
./nsrc runA.mac     # run with a macro file
```

**The main classes (what you write).**

| **Class**                                            | **Mandatory?** | **What it does**                                                                   | **In our application (Section 7.4)**       |
|------------------|------------------|------------------|------------------|
| `main()`                                             | yes            | creates `G4RunManager`, registers the classes below, executes the macro            | `nsrc.cc`                                  |
| `G4VUserDetectorConstruction::Construct()`           | yes            | materials, solids (`G4Box`, `G4Orb`…), logical and physical volumes                | PE block, Pb slab, 15 He-3 spheres; Godiva |
| Physics list (e.g. `QGSP_BIC_HP`)                    | yes            | which particles and interactions; `_HP` = high-precision neutron data below 20 MeV | `QGSP_BIC_HP` + `G4ThermalNeutrons`        |
| `G4VUserActionInitialization::Build()`               | yes            | creates the user actions                                                           | `ActionInitialization`                     |
| `G4VUserPrimaryGeneratorAction::GeneratePrimaries()` | yes            | the source: one primary particle per event                                         | isotropic Watt neutron                     |
| `G4UserRunAction`                                    | optional       | begin/end of run: open files, normalise, write results                             | writes `nsrc_problemA.csv`                 |
| `G4UserEventAction`, `G4UserTrackingAction`          | optional       | begin/end of each event or track                                                   | —                                          |
| `G4UserSteppingAction::UserSteppingAction()`         | optional       | called after **every step**: the place for custom scoring                          | track length in detectors, He-3 reactions  |

**How Geant4 processes a calculation.** The vocabulary is *run → event → track → step* \[25\]. A **run** (`/run/beamOn N`) contains $N$ **events**; an event starts with the primary particle(s) from your generator; every particle (primary or secondary) is a **track** taken from a stack; each track advances in **steps**. At each step, every physics process that applies to the particle proposes a distance to its next interaction — sampled from its cross section exactly as in Eq. (1.3) — and the shortest proposal, or the distance to the next volume boundary, wins. The particle moves, the winning process acts (elastic scatter, capture, fission…), secondaries are pushed on the stack, and your stepping action is called. When the stack is empty the event ends; when all events are done, your run action writes the results.

![How Geant4 processes a calculation: run, event, track and step, with the user hooks.](media/rId195.png){width=80%}

**Typical commands in a macro.** `/run/initialize` (build geometry and physics), `/run/beamOn 1000000` (start), `/random/setSeeds 1 2` (reproducibility), `/vis/open` … (visualisation), `/control/execute file.mac`. Our application adds `/nsrc/problem A|B`.

**What Geant4 does not do.** It has no built-in $k$-eigenvalue iteration and no automatic tally statistics: the user computes means and errors (our `RunAction`). That is why Godiva’s $k_{eff}$ is computed with MCNP, OpenMC or KENO.

### 7.0.2 MCNP6

**What it is.** MCNP (Monte Carlo N-Particle, Los Alamos) is a general-purpose, continuous-energy, generalised-geometry transport code for neutrons, photons, electrons and many other particles \[18\]. It is distributed by RSICC under export control.

**How to use it.** You write one text file, the *input deck*: a title line; **cell cards** (each cell = material, density, a region bounded by surfaces, importance); a blank line; **surface cards** (planes, spheres, macrobodies such as `RPP`); a blank line; **data cards** (`MODE`, materials `M`, thermal tables `MT`, source `SDEF` or `KCODE`, tallies `F1…F8`, `NPS`). Section 7.3 explains every card of our two decks.

**How to run it.**

```bash
mcnp6 i=cf252_shield.i              # serial
mcnp6 i=cf252_shield.i tasks 8      # 8 OpenMP threads
mpirun -np 64 mcnp6.mpi i=godiva.i  # MPI on a cluster
mcnp6 ip i=godiva.i                 # plot the geometry before running
mcnp6 c runtpe=runtpe               # continue an interrupted run
```

The run produces an output file `outp` and a continue-run file `runtpe` (plus `mctal` for tallies in machine-readable form and `meshtal` for mesh tallies) \[18\].

**How MCNP processes a calculation.** After reading and checking the input and loading the ACE data tables listed in `xsdir`, MCNP runs *histories*: sample a source particle; sample the distance to collision and compare it with the distance to the next surface; at a surface, enter the next cell (applying importance splitting or roulette); at a collision, choose the nuclide, the reaction and the outgoing energy and direction; score tallies; continue until the particle is absorbed, escapes or is killed. In a `KCODE` run the histories are grouped into cycles exactly as in our `mc_keff` (Chapter 1): fission sites of one cycle are the source of the next, inactive cycles are skipped, and $k$ is averaged over the active ones.

![How MCNP processes a calculation.](media/rId199.png){width=80%}

**How to read the output.** Check, in this order: (1) warnings and fatal errors at the top; (2) for `KCODE`, the Shannon entropy and the final $k_{eff}$ with its confidence intervals; (3) for each tally, the **ten statistical checks** (relative error, VOV, figure-of-merit stability, slope of the score tail — Chapter 6); only tallies that pass them should be reported.

### 7.0.3 OpenMC

**What it is.** OpenMC is an open-source Monte Carlo code for neutron and photon transport, developed at MIT and Argonne \[14\]. The core is C++; the user interface is a Python package (`openmc`) that builds the model, runs the code and reads the results.

**How to install it.** The simplest route is conda-forge \[26\]:

```bash
conda create --name openmc-env openmc
conda activate openmc-env
export OPENMC_CROSS_SECTIONS=/path/to/endfb-vii.1-hdf5/cross_sections.xml
```

OpenMC finds its nuclear data through a `cross_sections.xml` file named either in `settings.xml` or in the `OPENMC_CROSS_SECTIONS` environment variable \[26\]; forgetting it is the most common first error.

**The main Python objects.**

| **Object**                                                                                                              | **What it describes**                                                                       |
|------------------------------------|------------------------------------|
| `openmc.Material`                                                                                                       | nuclides/elements, density, $S(\alpha,\beta)$ tables                                        |
| `openmc.Sphere`, `openmc.Plane`, `openmc.model.RectangularParallelepiped` …                                             | surfaces; `-s` / `+s` give the inside / outside half-spaces                                 |
| `openmc.Cell`, `openmc.Universe`, `openmc.Geometry`                                                                     | regions filled with materials                                                               |
| `openmc.Settings`                                                                                                       | run mode (`'fixed source'` or `'eigenvalue'`), particles, batches, inactive batches, source |
| `openmc.IndependentSource` + `openmc.stats.*`                                                                           | where, in which direction, at what energy particles are born                                |
| `openmc.Tally` with filters (`CellFilter`, `EnergyFilter`, `MeshFilter`) and scores (`'flux'`, `'(n,p)'`, `'fission'`…) | what to count                                                                               |
| `openmc.Model`                                                                                                          | bundles everything; `export_to_model_xml()`, `run()`                                        |
| `openmc.StatePoint`                                                                                                     | reads the results file                                                                      |

**How OpenMC processes a calculation.** The Python script writes XML; the `openmc` executable reads it, loads the HDF5 data, and loops over **batches** and, inside each batch, over **particles** (in parallel with threads and MPI). Each particle is transported exactly as in MCNP; tallies accumulate; at the end of a batch OpenMC updates $k$ and the Shannon entropy (eigenvalue mode) and the batch statistics of every tally. Results are written to `statepoint.N.h5` and read back in Python.

![How OpenMC processes a calculation.](media/rId203.png){width=80%}

**How to run our model.** `python3 build_models.py godiva --run` builds the model, runs OpenMC and prints the detector table (Section 7.2).

### 7.0.4 SCALE

**What it is.** SCALE (Oak Ridge National Laboratory) is a *suite* of verified and validated tools for criticality safety, reactor physics, radiation shielding, source-term characterisation and sensitivity/uncertainty analysis \[19\]. It contains **both** families of Chapter 8: Monte Carlo codes (KENO V.a, KENO-VI, Monaco, Shift) and deterministic codes (XSDRNPM 1-D $S_{N}$, Denovo 3-D $S_{N}$, Polaris lattice code).

**How it is organised.** You do not call a single code; you call a **sequence** — a chain of modules run in order. The first line of the input names it (`=csas6`, `=csas1`, `=mavric`, `=t-depl` …). Typical sequences used here:

| **Sequence** | **Modules called**                                 | **Method**                         | **Our input**            |
|------------------|------------------|------------------|------------------|
| CSAS6        | XSProc → KENO-VI                                   | Monte Carlo $k$ (CE or multigroup) | `godiva_csas6.inp`       |
| CSAS1        | XSProc → XSDRNPM                                   | 1-D deterministic $S_{N}$          | `godiva_csas1_xsdrn.inp` |
| MAVRIC       | XSProc → Denovo (adjoint $S_{N}$) → CADIS → Monaco | hybrid fixed source                | `cf252_mavric.inp`       |

**How to run it.** Every SCALE input is run with the runtime driver `scalerte`, which processes the input, finds each `=SEQUENCE` and calls the relevant modules; alternatively everything can be done from the Fulcrum graphical interface (input editing with auto-completion, running, output review, 3-D plots) \[19\], \[27\]:

```bash
scalerte godiva_csas6.inp              # creates godiva_csas6.out
scalerte -m -T /scratch/tmp file.inp   # keep temporary files in a chosen directory
```

**How SCALE processes a calculation.** `scalerte` starts the sequence. **XSProc** first turns the composition block into number densities and — for multigroup calculations — performs **resonance self-shielding**: the problem-dependent version of the Bondarenko and NR/WR treatment of Chapter 4. The transport module then runs (KENO-VI tracks neutrons generation by generation; XSDRNPM sweeps the $S_{N}$ equations; MAVRIC first solves an adjoint $S_{N}$ problem with Denovo to build importance maps, then runs Monaco). Results go to `input.out`, with additional data files for plotting in Fulcrum.

![How SCALE processes a calculation: the runtime driver, XSProc and the transport modules.](media/rId207.png){width=80%}

### 7.0.5 Which code for which task — and how they relate to our small codes

| **Task**                      | **Our course code**                            | **Production code(s)**                                                           |
|------------------------|------------------------|------------------------|
| $k_{eff}$ of a bare system    | `mc_keff` (Ch. 1), `sn_slab`, `diff1d` (Ch. 2) | MCNP `KCODE`, OpenMC eigenvalue, SCALE CSAS6 (MC), CSAS1/XSDRNPM (deterministic) |
| Detector response to a source | `mc_fixed` (Ch. 1)                             | MCNP `SDEF` + F4/F5, OpenMC fixed source, Geant4, MAVRIC                         |
| Resonance self-shielding      | `resonance` (Ch. 4)                            | SCALE XSProc; MCNP/OpenMC treat it exactly in continuous energy                  |
| Deep penetration              | implicit capture (Ch. 1)                       | MCNP weight windows, MAVRIC CADIS                                                |
| Source convergence checks     | Shannon entropy in `mc_keff`                   | MCNP `HSRC`, OpenMC `entropy_mesh`, KENO                                         |

**Key points to remember.** (1) Geant4 is a toolkit you program; MCNP, OpenMC and SCALE are programs you feed an input. (2) All four sample random walks with exactly the algorithms of Chapter 1. (3) Always check the geometry by plotting it first, and check the statistical diagnostics before quoting a number. (4) Only MCNP, OpenMC and SCALE compute $k_{eff}$; SCALE additionally offers deterministic and hybrid methods in the same package.

## 7.1 The two problems

Both problems use the same fifteen detectors: He-3 spheres of radius 2 cm filled to 4 atm at 293 K (atom density $1.0014 \times 10^{- 4}$ b$^{- 1}$cm$^{- 1}$), centred in the $z = 0$ plane at distances $R = 25$, 50, 100 cm from the origin and at angles $\theta = 0{^\circ},45{^\circ},90{^\circ},135{^\circ},180{^\circ}$ measured from the $+ x$ axis. The detector response is the He-3(n,p) reaction rate (MT 103), $\int\Sigma_{n,p}(E)\phi(E)\, dV$, per source neutron.

**Problem A — Cf-252 in a lead-shielded polyethylene block.** A point Cf-252 spontaneous-fission source at the origin, with the Watt spectrum $f(E) \propto e^{- E/a}\sinh\sqrt{bE}$, $a = 1.025$ MeV, $b = 2.926$ MeV$^{- 1}$ \[VERIFY: MCNP default Watt parameters for Cf-252 spontaneous fission; the Watt-fit evaluation of Cf-252 is Fröhner \[16\]\], sits inside a polyethylene cube (CH$_{2}$, 0.95 g cm$^{- 3}$, H bound in polyethylene: thermal scattering law $S(\alpha,\beta)$) of side 30 cm; a 5 cm lead slab (11.35 g cm$^{- 3}$) covers the $+ x$ face. The room is dry air out to 200 cm. Physics content: moderation in hydrogen, thermalisation, fast-neutron attenuation and scattering in lead, angular anisotropy of the leakage, $1/R^{2}$ geometric fall-off modified by air scattering.

**Problem B — Godiva.** A bare sphere of highly enriched uranium metal (ICSBEP HEU-MET-FAST-001 \[17\]): radius 8.7407 cm, atom densities U-234 $4.9184 \times 10^{- 4}$, U-235 $4.4994 \times 10^{- 2}$, U-238 $2.4984 \times 10^{- 3}$ b$^{- 1}$cm$^{- 1}$ \[VERIFY radius and densities against the current ICSBEP handbook; another evaluation quotes 8.7404 cm\], benchmark $k_{eff} = 1.0000 \pm 0.0010$ \[VERIFY\]. The detectors are in vacuum. Physics content: fast fission chain, $k$-eigenvalue, fission spectrum leakage. The one-group sphere Ua-1-0-SP of Chapters 1–2 is a “one-group Godiva”.

![Geometry of the two problems in the z=0 plane (detectors drawn enlarged).](media/rId213.png){width=80%}

**Status of the inputs.** None of the four production codes could be run in the authoring environment (MCNP and SCALE are licence-controlled; Geant4 and OpenMC, with their nuclear data, were not installed). The inputs below are complete and annotated but **untested**; they are to be run by a licensed user, and Section 7.6 lists the results they must reproduce. Lines whose keyword syntax could not be checked against the current manual are marked \[VERIFY\].

## 7.2 OpenMC (Python API) \[14\]

OpenMC builds the model as Python objects and writes XML; the file `build_models.py` creates both problems.

| **Function / object**        | **What it does**                                                                                                                                                                                                                                                                                                     |
|------------------------------------|------------------------------------|
| `detector_cells(he3, outer)` | builds the 15 `openmc.Sphere` surfaces and `openmc.Cell`s; appends the outside half-space of each sphere to the list that defines the surrounding air / void cell, so that detectors are cut out of it                                                                                                               |
| `he3_material()`             | `openmc.Material` with nuclide `He3`, density in atom/b-cm                                                                                                                                                                                                                                                           |
| `problem_a()`                | polyethylene (`add_element('H',2)`, `add_element('C',1)`, `add_s_alpha_beta('c_H_in_CH2')`), lead, air; the cube and slab as `RectangularParallelepiped` regions; `Settings(run_mode='fixed source')`; `IndependentSource` with `stats.Point`, `stats.Isotropic`, `stats.Watt(a=1.025e6, b=2.926e-6)` — **eV units** |
| `problem_b()`                | HEU material with `set_density('sum')`; `Settings(run_mode='eigenvalue', particles=10000, batches=300, inactive=50)`; Shannon-entropy mesh over the core for source-convergence checks                                                                                                                               |
| `add_tallies()`              | cell filter on detectors with scores `flux` and `(n,p)`; energy-binned spectra; a $220 \times 220$ mesh tally of the flux in the $z = 0$ plane                                                                                                                                                                       |
| `report()`                   | reads the statepoint, prints flux, relative error and He-3(n,p) rate for each $(R,\theta)$, and $k_{eff}$                                                                                                                                                                                                            |

**Listing —** `prod/openmc/build_models.py`

{{CODE:python:../lecture_codes/code/prod/openmc/build_models.py}}

## 7.3 MCNP6 \[18\]

An MCNP input consists of a title card, the cell cards, a blank line, the surface cards, a blank line and the data cards. Reading the Problem A input card by card:

-   **Cell cards** `j m d geom imp:n=1`: cell number, material number, density (negative = g cm$^{- 3}$, positive = atoms b$^{- 1}$cm$^{- 1}$), geometry as a Boolean of signed surfaces (`-1` = inside surface 1), importance. Cell 30 (air) is *inside* the outer sphere 99 and *outside* everything else; cell 31 (importance 0) is the graveyard that kills escaping neutrons.
-   **Surface cards**: `RPP xmin xmax ymin ymax zmin zmax` (box macrobody), `SPH x y z r`, `SO r` (sphere at the origin).
-   `MODE N` — neutron transport only.
-   `SDEF POS=0 0 0 ERG=D1` with `SP1 -3 1.025 2.926` — point source with the built-in Watt function (function −3, parameters $a$, $b$).
-   `M1 1001.80c 2 6000.80c 1` and `MT1 poly.20t` — polyethylene and its $S(\alpha,\beta)$ table; **omitting the MT card is the most common error in moderated problems** (Section 7.7).
-   `F4:N` **+** `FM4 (-1 3 103)` — cell-averaged flux in the 15 detectors multiplied by the atom density of the cell (`-1`) and by the cross section of material 3 for reaction 103 (n,p): reactions cm$^{- 3}$ per source neutron.
-   `F14:N` **+** `E14` — energy-binned detector flux.
-   `F25:N x y z R0` — point detectors at the 15 detector centres (next-event estimator), an independent estimate of the same flux.
-   `NPS 1e8` — histories.

The Godiva input replaces the source by `KCODE 10000 1.0 50 300` (10 000 neutrons per cycle, initial guess 1.0, 50 inactive of 300 cycles) and `KSRC` (initial source points), and adds an `F1` surface current with energy bins for the leakage spectrum.

**Listing —** `prod/mcnp/cf252_shield.i`

{{CODE:text:../lecture_codes/code/prod/mcnp/cf252_shield.i}}

**Listing —** `prod/mcnp/godiva.i`

{{CODE:text:../lecture_codes/code/prod/mcnp/godiva.i}}

## 7.4 Geant4 \[15\]

Geant4 is a C++ toolkit, not a program: the user writes the classes below and links them with the toolkit. It is a *fixed-source* code; it has no built-in $k$-eigenvalue iteration.

| **File / class**                              | **Role**                                                                                                                                                    | **Key calls**                                                                                                                                                                                                                              |
|------------------------|------------------------|------------------------|
| `nsrc.cc` — `main()`                          | creates the run manager, registers the user classes, executes a macro                                                                                       | `G4RunManagerFactory::CreateRunManager`, `QGSP_BIC_HP` (high-precision neutron data below 20 MeV), `G4ThermalNeutrons` (thermal scattering for `TS_` elements) \[VERIFY availability in your version\]                                     |
| `DetectorConstruction::Construct()`           | materials and geometry for Problem A or B (UI command `/nsrc/problem A|B`)                                                                                  | He-3 gas built from a `G4Isotope` at 4 atm; polyethylene with element `TS_H_of_Polyethylene`; `G4_Pb`; Godiva uranium from isotopic atom fractions, density from $\sum N_{i}A_{i}/N_{A}$; 15 `G4Orb` detectors placed with `G4PVPlacement` |
| `PrimaryGeneratorAction::GeneratePrimaries()` | one source neutron per event: isotropic direction; Watt energy by rejection (`SampleWatt`, verified in Section 1.1); Godiva: uniform position in the sphere | `G4ParticleGun`                                                                                                                                                                                                                            |
| `SteppingAction::UserSteppingAction()`        | scoring: adds the step length inside detector $i$ to a **track-length estimator**; counts He-3 reactions; for Godiva counts neutrons produced by `nFission` | `G4Step::GetStepLength`, `GetProcessDefinedStep`                                                                                                                                                                                           |
| `RunAction::EndOfRunAction()`                 | converts sums to flux per source neutron, $\phi_{i} = \sum\ell/\left( V_{i}N \right)$, writes `nsrc_problemA.csv`                                           | —                                                                                                                                                                                                                                          |
| `runA.mac`, `runB.mac`                        | select the problem, initialise, seed, `beamOn`                                                                                                              | `/nsrc/problem`, `/run/beamOn`                                                                                                                                                                                                             |

For Godiva the Geant4 output “fission neutrons per source neutron” is the **first-generation multiplication** $k_{1}$ for a Watt-spectrum source spread uniformly in the sphere — *not* the fundamental-mode $k_{eff}$, because the source is not iterated to the fission eigen-distribution (Section 7.7). The full sources are in Appendix C; the scoring routine is:

```text
void SteppingAction::UserSteppingAction(const G4Step* step)
{
  if (step->GetTrack()->GetDefinition() != G4Neutron::Definition()) return;
  auto* lv = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetLogicalVolume();
  for (int i = 0; i < 15; ++i)
    if (lv == fDet->detLV[i]) {
      fRun->AddTrackLength(i, step->GetStepLength());          // track-length estimator
      const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
      if (p && p->GetProcessName() == "neutronInelastic") fRun->AddReaction(i);  // He-3(n,p)
      break;
    }
  /* ... count nFission secondaries for Godiva ... */
}
```

## 7.5 SCALE \[19\]

SCALE supplies **both** families of methods in one package, which makes it ideal for Chapter 8:

| **Input**                | **Sequence**                     | **Method**                                                                                                                                                            |
|------------------------|------------------------|------------------------|
| `godiva_csas6.inp`       | CSAS6 → KENO-VI                  | continuous-energy Monte Carlo $k$-eigenvalue (`ce_v7.1`); `gen=350 npg=10000 nsk=50`                                                                                  |
| `godiva_csas1_xsdrn.inp` | CSAS1 → XSDRNPM                  | **deterministic** 1-D spherical $S_{16}$, 252 groups — the same sphere solved with discrete ordinates                                                                 |
| `cf252_mavric.inp`       | MAVRIC = Denovo + CADIS + Monaco | **hybrid**: a 3-D $S_{N}$ adjoint (Denovo) for the hardest detector builds weight windows and a biased source (CADIS \[13\]); Monaco then runs multigroup Monte Carlo |

Composition lines read `nuclide mixture 0 atom-density temperature end` (or `name mixture den=ρ 1.0 T end`). KENO-VI geometry uses `sphere`, `cuboid`, `media mixture bias regions` and `boundary`. In MAVRIC the `definitions` block holds detector `location`s, the He-3 (n,p) `response`, the Watt `distribution` and the Denovo `gridGeometry`; `importanceMap` points the adjoint source at detector 11 ($R = 100$ cm, $\theta = 0{^\circ}$, behind the lead), the deepest-penetration tally.

**Listing —** `prod/scale/godiva_csas6.inp`

{{CODE:text:../lecture_codes/code/prod/scale/godiva_csas6.inp}}

The MAVRIC and XSDRNPM inputs are listed in Appendix C.

## 7.6 What the runs must reproduce — a verification checklist

Before believing any detector number, the licensed user should check:

1.  **Godiva** $k_{eff}$ within about $2\sigma$ of $1.0000 \pm 0.0010$ (benchmark uncertainty \[17\]) for MCNP, OpenMC and KENO-VI with ENDF/B-VII.1 data, and the XSDRNPM $S_{16}$ value within the group-structure error of the Monte Carlo values; monitor the Shannon entropy (OpenMC `entropy_mesh`, MCNP `HSRC`) for a plateau before the first active cycle.
2.  **Spherical symmetry (Problem B).** At each $R$ the five angular detectors must agree within statistics — a free test of geometry, source sampling and tallies.
3.  **Inverse-square law (Problem B).** In vacuum the detector flux is $\phi(R) \approx P_{L}/\left( 4\pi R^{2} \right)$ per fission neutron, with $P_{L}$ the leakage probability. In the one-group model, criticality requires $1 - P_{L} = \Sigma_{a}/\left( \nu\Sigma_{f} \right)$, i.e. $P_{L} = 0.556$, giving $\phi \approx 7.1 \times 10^{- 5}$, $1.8 \times 10^{- 5}$ and $4.4 \times 10^{- 6}$ cm$^{- 2}$ per fission neutron at 25, 50 and 100 cm; the real Godiva should be of the same order, and the ratios between radii must be 4 and 16 to within the finite-detector correction.
4.  **Cell versus point detector (both problems).** F4 and F5 (MCNP), or cell flux and the analytic $1/R^{2}$ value, must agree within statistics.
5.  **Problem A anisotropy.** The fast flux at $\theta = 0{^\circ}$ (through lead) differs from $180{^\circ}$ (through 15 cm of bare polyethylene); the 45° and 135° detectors see the block corners, i.e. longer hydrogen paths ($15\sqrt{2}$ cm) and a softer spectrum. Thermal-group flux must be sensitive to the $S(\alpha,\beta)$ table — run once without it to see how large the error is.
6.  **Code-to-code agreement.** MCNP, OpenMC, Geant4 and MAVRIC for Problem A should agree within combined statistics plus the spread expected from different data libraries and thermal-scattering treatments (typically a few per cent for the thermal He-3 response); the FOM of MAVRIC for detector 11 should be orders of magnitude above analog MCNP.

A blank result table (to be filled by the licensed user) is provided in Exercise 7.1.

## 7.7 Pitfalls specific to production codes

-   **Units.** OpenMC uses eV for the Watt parameters ($a = 1.025 \times 10^{6}$ eV, $b = 2.926 \times 10^{- 6}$ eV$^{- 1}$), MCNP and SCALE use MeV; a unit error moves the source spectrum by a factor of $10^{6}$ and the code still runs.
-   **Density sign in MCNP** (negative = g cm$^{- 3}$, positive = atoms b$^{- 1}$cm$^{- 1}$).
-   **Missing thermal scattering laws** (`MT poly.20t`, `c_H_in_CH2`, `TS_H_of_Polyethylene`): free-gas hydrogen over-predicts thermal up-scattering and distorts the He-3 response.
-   **Library mixing** (e.g. ENDF/B-VII.1 `.80c` with VIII.0 $S(\alpha,\beta)$ tables) — keep one evaluation throughout.
-   **Point detectors near scatterers** have unbounded variance — use an exclusion radius $R_{0}$ or cell tallies.
-   **Geant4 is not a criticality code**: the “$k$” from one generation depends on the assumed starting source; use MCNP/OpenMC/KENO for $k_{eff}$.
-   **Detectors perturb each other.** 15 He-3 spheres are thin absorbers, but a real He-3 tube with polyethylene moderator would not be: each geometry must model the actual detector.
-   **The deep-penetration detector** ($R = 100$ cm behind lead) has the lowest FOM: in analog MCNP/OpenMC it may need weight windows; MAVRIC/CADIS addresses this automatically (Chapter 8).

## 7.8 Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**7.1** Fill the table $\{ R,\theta\} \times \{\text{MCNP F4, MCNP F25, OpenMC, Geant4, MAVRIC}\}$ for Problem A, with relative errors, and identify every pair of entries that disagrees by more than $3\sigma$. Propose a reason for each.

**7.2** Convert the per-source-neutron He-3 reaction rate to counts per second for a 10 µg Cf-252 source, and estimate the counting time for 1% statistics at $R = 100$ cm, $\theta = 0{^\circ}$.

**7.3** Explain why the five angular detectors at one radius must agree in Problem B but not in Problem A, and what result in Problem B would indicate a geometry error.

**7.4** Starting Geant4 Godiva with a uniform Watt source gives a first-generation multiplication $k_{1}$. Explain, using Eq. (1.5), why $k_{1} \neq k_{eff}$ and how one would iterate Geant4 generation by generation to obtain $k_{eff}$.

**7.5** Rewrite the OpenMC source for an AmBe $(\alpha,n)$ source using a tabulated spectrum (`openmc.stats.Tabular`) and identify every other change needed.

## References for Chapter 7

\[13\] Wagner & Haghighat (1998). \[14\] Romano et al. (2015). \[15\] Agostinelli et al. (2003). \[16\] Fröhner (1990). \[17\] ICSBEP Handbook, HEU-MET-FAST-001. \[18\] MCNP6.2 user manual (LA-UR-17-29981). \[19\] SCALE 6.3 user manual. \[25\] Geant4 Book For Application Developers. \[26\] OpenMC User’s Guide. \[27\] ORNL SCALE training material.

# Chapter 8 — Deterministic versus Monte Carlo: Which Is Better, and Why?

> **In simple words.** Which method is better? Neither in general. Deterministic methods are fast and noise-free when the problem is small or smooth enough to chop into pieces; Monte Carlo is the method of choice when the geometry or the physics is too complicated to chop up faithfully. The best modern tools use both together.

## 8.1 The question is badly posed — until the problem is specified

Both families solve the same equation (0.1) and need the same nuclear data. They differ in *what they approximate* and therefore in *how their errors behave*. The evidence of Chapters 1 and 2 allows a quantitative answer.

## 8.2 Accuracy: two kinds of error

|                        | **Deterministic (**$S_{N}$**, diffusion, CP)**                                                                                                                      | **Monte Carlo**                                                                                            |
|------------------------|------------------------|------------------------|
| Error type             | systematic: truncation in angle, space, energy                                                                                                                      | statistical: $\sigma \propto N^{- 1/2}$; no truncation in angle, space or energy (continuous-energy codes) |
| Convergence            | $O\left( h^{p} \right)$, $O\left( N^{- q} \right)$: we measured $p = 2.00$ (diamond difference), angular $N^{- 2.1}$ (Gauss–Legendre) or much faster (double-Gauss) | $N^{- 0.493}$ measured, $N^{- 1/2}$ theory, in *any* dimension                                             |
| Error estimate         | requires mesh / quadrature refinement (Richardson)                                                                                                                  | comes free with every tally, *if* histories are independent (Pitfall 2 of Ch. 1 shows when it is not)      |
| Characteristic failure | ray effects, negative fluxes, model error (diffusion: 5–11% in $k$ for our small systems)                                                                           | undersampling of rare events, unconverged source, under-estimated σ                                        |
| What you get           | the whole $\psi\left( \mathbf{r},\Omega,E \right)$                                                                                                                  | only the quantities tallied                                                                                |

A deterministic result is *biased but noiseless*; a Monte Carlo result is *unbiased but noisy*. The deterministic bias can be made as small as desired by refinement, but it is easy to forget to check; the Monte Carlo noise can be made as small as desired by more histories, but local tallies converge far more slowly than global ones.

## 8.3 Cost: a measured comparison

For Ua-1-0-SL (one group, one dimension) we measured wall-clock time against the error in $k$ for the Fortran codes (process start-up included):

| **Method**             | **settings**                | **error in** $k$           | **time (s)** |
|------------------|------------------|------------------|------------------|
| Monte Carlo            | $N = 1000$ × 200 active     | $2.2 \times 10^{- 3}$ (1σ) | 0.031        |
| Monte Carlo            | $N = 64\, 000$ × 200 active | $3.3 \times 10^{- 4}$ (1σ) | 1.76         |
| $S_{8}$-DG, 40 cells   |                             | $8.0 \times 10^{- 5}$      | 0.003        |
| $S_{16}$-DG, 320 cells |                             | $1.9 \times 10^{- 7}$      | 0.033        |
| $S_{32}$-DG, 640 cells |                             | $5 \times 10^{- 8}$        | 0.13         |

![Cost against accuracy for the one-group slab: the deterministic method is several orders of magnitude cheaper in 1-D.](media/rId228.png){width=80%}

To match the $S_{16}$ accuracy of $2 \times 10^{- 7}$ Monte Carlo would need $\left( 3.3 \times 10^{- 4}/2 \times 10^{- 7} \right)^{2} \approx 3 \times 10^{6}$ times more histories — about two months on one core. **In one dimension, with one group, deterministic methods win by six or more orders of magnitude.**

Why does the picture reverse in real reactor and shielding problems? Count unknowns. A 3-D $S_{N}$ calculation with $10^{7}$ cells, 300 groups and $S_{16}$ (288 directions) carries $\sim 10^{12}$ angular-flux unknowns, plus memory and meshing of every pin and detector; the deterministic cost grows with the *size of phase space*, whatever the question. The Monte Carlo cost depends on the *question*: an integral quantity such as $k_{eff}$ to $10^{- 4}$ needs $\sim 10^{8}$ histories regardless of geometric detail, in continuous energy and exact geometry. The cross-over in favour of Monte Carlo occurs when geometric complexity, continuous-energy physics or the need to avoid any discretisation dominates — which is the case for most criticality-safety and many detector problems.

## 8.4 Where each wins

| **Situation**                                                  | **Preferred**                                                                                                 | **Reason (evidence in these notes)**                                                      |
|------------------------|------------------------|------------------------|
| 1-D/2-D lattice cells, many cases, sensitivity studies         | deterministic (CP, MOC, $S_{N}$)                                                                              | noiseless, fast, whole solution; Table 2.3, Section 8.3                                   |
| Full-core design with feedback and depletion                   | deterministic (nodal diffusion) with lattice-code cross sections                                              | speed; small statistical noise would corrupt feedback                                     |
| Criticality safety, benchmark analysis (Godiva)                | Monte Carlo                                                                                                   | exact geometry, continuous energy; Chapter 7                                              |
| Small systems, voids, streaming, strong absorbers              | Monte Carlo or high-order transport — **not diffusion**                                                       | diffusion 5–11% low/high in $k$ (Table 2.3), Table 2.1                                    |
| Localised sources in weakly scattering media                   | Monte Carlo (or $S_{N}$ with first-collision source)                                                          | ray effects (Pitfall 3 of Ch. 2)                                                          |
| Deep penetration, detectors far behind shields                 | **hybrid** (deterministic adjoint + Monte Carlo)                                                              | analog FOM falls by $> 10^{3}$ between 2 and 10 mfp (Table 1.3)                           |
| Whole-field quantities (flux maps, adjoints, perturbations)    | deterministic                                                                                                 | MC gives only what is tallied                                                             |
| Quantum ground states (hydrogen: 1 dimension after separation) | deterministic                                                                                                 | FD/Numerov reach $10^{- 10}$ in milliseconds                                              |
| Quantum many-body ground states                                | Monte Carlo (VMC, DMC)                                                                                        | the dimension $3N_{e}$ makes grids impossible; error $\propto N^{- 1/2}$ in any dimension |
| Resonance self-shielding, many temperatures and dilutions      | deterministic tables (Bondarenko, NR/WR) for production; Monte Carlo or fine-group slowing down for reference | both exact methods agree within 1.2σ, NR fails by 10% at low dilution (Table 4.1)         |
| Within-group problems with $c \rightarrow 1$                   | deterministic with DSA or Krylov acceleration                                                                 | SI 9005 sweeps, GMRES 414, DSA 10 (Table 5.2)                                             |
| Large, loosely coupled cores (DR → 1)                          | either, but accelerated: Wielandt / CMFD                                                                      | 585 → 28 outer iterations (Table 5.1); MC local error bars 7.8× too small (Ch. 1)         |

**The two families compute the same mathematics.** Chapter 3 showed it most directly: Monte Carlo sampled the Neumann series of collisions term by term, the collision-probability recurrence summed the same terms, and both agreed with the $S_{N}$ transmission to six digits. Chapter 4 did the same for resonance absorption: analog Monte Carlo and the deterministic slowing-down recurrence agree to within statistics in all eighteen cases. The differences between the families are therefore not in *what* they compute but in *how the error behaves* — discretisation (Chapter 6, Table 6.3) against statistics (Table 6.2).

## 8.5 Hybrid methods: the modern answer

The two families are complementary, and the most powerful production schemes combine them.

-   **CADIS / FW-CADIS** \[13\]: a coarse deterministic *adjoint* solution $\phi^{\dagger}$ gives the importance of every region of phase space to the detector. The Monte Carlo source is biased in proportion to $\phi^{\dagger}q$ and weight windows are set to $\propto 1/\phi^{\dagger}$. In the zero-variance limit every particle contributes the same score (compare the zero-variance property of VMC, Eq. 1.8). Our MAVRIC input for Problem A is exactly this scheme.
-   **Acceleration of Monte Carlo criticality calculations** with coarse-mesh deterministic (CMFD) solutions to converge the fission source faster — the cure for Pitfall 1 of Chapter 1.
-   **Deterministic codes with Monte Carlo cross sections**: lattice calculations by Monte Carlo provide homogenised group constants for nodal diffusion.

## 8.6 Verdict

Neither method is “better”. Deterministic methods are better when phase space is small or smooth enough to mesh, when the whole solution or many solutions are needed, and when noise is unacceptable; Monte Carlo is better when the geometry or the energy dependence is too complex to discretise faithfully, when a few integral answers are wanted, and when the dimension is high. The decisive practical advantage of Monte Carlo is that it has **no discretisation error to verify** — its remaining errors (statistics, source convergence, data) are diagnosable with the tools of Chapter 1. The decisive advantage of deterministic methods is **efficiency and completeness** — at the price of discretisation errors that must be measured by refinement, as in Chapter 2. A well-trained analyst uses each to check the other: the same Godiva sphere by KENO-VI and XSDRNPM, the same slab by Monte Carlo and $S_{N}$ (Tables 1.1 and 2.3) — and, for the hardest problems, uses them together.

## References for Chapter 8

\[1\] Lewis & Miller (1984), Chs. 3, 7. \[2\] Kalos & Whitlock (2008), Ch. 6, Sec. 8.1. \[8\] Adams & Larsen (2002). \[11\] Brown (2006). \[13\] Wagner & Haghighat (1998).

# Appendix A — Worked Solutions to the Exercises

## Chapter 1

**1.1 Uniform point in a sphere; point on its surface.** The fraction of volume inside radius $r$ is $F(r) = r^{3}/R^{3}$. Setting $F(r) = \xi$ gives $r = R\xi^{1/3}$; the direction of the position vector is isotropic, $\mu = 2\xi_{2} - 1$, $\varphi = 2\pi\xi_{3}$. A point *on* the surface has $r = R$ and the same isotropic $(\mu,\varphi)$, because the area element $R^{2}\, d\mu\, d\varphi$ is uniform in $\mu$ and $\varphi$. (Sampling $\theta$ uniformly instead of $\mu$ would crowd points at the poles — a common error.)

*Program:* `exercises/ex1_1.py` (self-contained; `python3 ex1_1.py`).

{{CODE:python:../lecture_codes/code/exercises/ex1_1.py}}

**1.2 Collision versus absorption estimator.** The collision density is $\Sigma_{t}\phi$ and the absorption density $\Sigma_{a}\phi$. The expectations are $\int\frac{\nu\Sigma_{f}}{\Sigma_{t}}\Sigma_{t}\phi\, dV = \int\nu\Sigma_{f}\phi\, dV$ and $\int\frac{\nu\Sigma_{f}}{\Sigma_{a}}\Sigma_{a}\phi\, dV = \int\nu\Sigma_{f}\phi\, dV$: identical. Which variance is smaller depends on leakage. In a large, highly scattering system ($\Sigma_{a} \ll \Sigma_{t}$, little leakage) almost every history ends in an absorption, so the absorption estimator scores a nearly constant $\nu\Sigma_{f}/\Sigma_{a}$, while the number of collisions — and with it the collision estimator — fluctuates geometrically: the **absorption** estimator has the smaller variance (in an infinite medium its variance is zero). In a small, leaky system the absorption estimator scores rarely, with a large value, and the **collision** estimator wins. The program below finds the variance ratio absorption/collision to be 0.11 for a 20 cm thick slab with $\Sigma_{a}/\Sigma_{t} = 0.05$, but 6.9 for a 0.6 cm slab. The track-length estimator $\sum\nu\Sigma_{f}\ell$ is usually best in optically thin regions; production codes combine the three estimators of $k$.

*Program:* `exercises/ex1_2.py` (self-contained; `python3 ex1_2.py`).

{{CODE:python:../lecture_codes/code/exercises/ex1_2.py}}

**1.3 Pure absorber.** The score is 1 with probability $p = e^{- T}$ and 0 otherwise, so $\sigma^{2} = p(1 - p)$ and the relative error of the mean is $R = \sqrt{(1 - p)/(Np)}$. For $R = 0.01$, $N = (1 - p)/\left( 10^{- 4}p \right)$: $T = 2$: $6.4 \times 10^{4}$; $T = 5$: $1.5 \times 10^{6}$; $T = 10$: $2.2 \times 10^{8}$ histories. The cost grows as $e^{T}$ — the deep-penetration problem in its simplest form.

*Program:* `exercises/ex1_3.py` (self-contained; `python3 ex1_3.py`).

{{CODE:python:../lecture_codes/code/exercises/ex1_3.py}}

**1.4 Survival biasing and Russian roulette are unbiased.** At a collision the analog game continues with weight 1 with probability $c$, expected outgoing weight $c$; implicit capture continues with weight $c$ with certainty — same expectation, so every tally has the same mean. Russian roulette keeps a particle of weight $w < w_{low}$ with probability $w/w_{s}$ and gives it weight $w_{s}$: expected weight $\left( w/w_{s} \right)w_{s} = w$. Both games preserve the expected weight at every step, hence the expected score. For a pure absorber $c = 0$: implicit capture sets $w = 0$ at the first collision, analog kills the particle — both score only uncollided transmission, with the same variance and cost, so the FOM is unchanged.

*Program:* `exercises/ex1_4.py` (self-contained; `python3 ex1_4.py`).

{{CODE:python:../lecture_codes/code/exercises/ex1_4.py}}

**1.5 Local energy and its variance.** With $\psi = e^{- \alpha r}$, $\nabla^{2}\psi = \left( \alpha^{2} - 2\alpha/r \right)\psi$, so $H\psi/\psi = - \frac{1}{2}\left( \alpha^{2} - 2\alpha/r \right) - 1/r = - \alpha^{2}/2 + (\alpha - 1)/r$. Under the density $\propto r^{2}e^{- 2\alpha r}$ (normalised: $4\alpha^{3}r^{2}e^{- 2\alpha r}$), $\langle r^{- 1}\rangle = \alpha$ and $\langle r^{- 2}\rangle = 2\alpha^{2}$. Hence $E(\alpha) = - \alpha^{2}/2 + (\alpha - 1)\alpha = \alpha^{2}/2 - \alpha$ and $\operatorname{Var}\left( E_{L} \right) = (\alpha - 1)^{2}\left( \langle r^{- 2}\rangle - \langle r^{- 1}\rangle^{2} \right) = \alpha^{2}(\alpha - 1)^{2}$. Check against Table 1.2: $\alpha = 0.9$: $0.0081$ (measured 0.0082); $\alpha = 0.6$: 0.0576 (0.0523); $\alpha = 1.4$: 0.314 (0.291). The measured values are slightly low for $\alpha$ far from 1 because the $1/r$ score has a long tail that a finite Metropolis run undersamples — Section 1.7, “heavy tails”.

*Program:* `exercises/ex1_5.py` (self-contained; `python3 ex1_5.py`).

{{CODE:python:../lecture_codes/code/exercises/ex1_5.py}}

**1.6 Gaussian trial function.** With $\psi = e^{- \beta r^{2}}$: $\langle T\rangle = 3\beta/2$ and $\langle V\rangle = - 2\sqrt{2\beta/\pi}$, so $E(\beta) = \frac{3\beta}{2} - 2\sqrt{\frac{2\beta}{\pi}}$. Setting $dE/d\beta = 0$: $\beta^{*} = 8/(9\pi) = 0.28294$, $E^{*} = - 4/(3\pi) = - 0.42441$ hartree, which lies $0.0756$ hartree (15%) above the exact $- 1/2$ — the variational bound is strict when the trial function has the wrong shape (no cusp at $r = 0$, wrong tail). Var$\left( E_{L} \right)$ is non-zero for every $\beta$.

*Program:* `exercises/ex1_6.py` (self-contained; `python3 ex1_6.py`).

{{CODE:python:../lecture_codes/code/exercises/ex1_6.py}}

**1.7 Dominance ratio.** For PUb, $D = 1/(3 \times 0.3264) = 1.0212$ cm, $L^{2} = D/\Sigma_{a} = 10.09$ cm$^{2}$. With the Marshak extrapolation $a + \frac{2}{3}\lambda_{tr} = 62.04$ cm, $B_{0} = \pi/(2 \times 62.04) = 0.02532$ cm$^{- 1}$ and, from Eq. (1.10), $DR = \left( 1 + L^{2}B_{0}^{2} \right)/\left( 1 + 9L^{2}B_{0}^{2} \right) = 0.951$. Reducing a first-harmonic error by $10^{- 3}$ needs $g = \ln 10^{- 3}/\ln 0.951 \approx 138$ generations, consistent with the ≈ 100 generations the Shannon entropy needed to flatten in Section 1.7 (the starting error was not purely first harmonic).

*Program:* `exercises/ex1_7.py` (self-contained; `python3 ex1_7.py`).

{{CODE:python:../lecture_codes/code/exercises/ex1_7.py}}

**1.8 Multiplicity generating function.** $G(z) = \sum_{\nu = 0}^{6}p_{\nu}z^{\nu}$, $G(1) = 1$. $G\prime(1) = \sum\nu p_{\nu} = \bar{\nu}$; $G''(1) = \sum\nu(\nu - 1)p_{\nu} = \overline{\nu(\nu - 1)}$. Diven factor $D = G''(1)/\left\lbrack G\prime(1) \right\rbrack^{2}$. Variance of $\nu$: $G''(1) + G\prime(1) - G\prime(1)^{2}$.

*Program:* `exercises/ex1_8.py` (self-contained; `python3 ex1_8.py`).

{{CODE:python:../lecture_codes/code/exercises/ex1_8.py}}

## Chapter 2

**2.1** $P_{1}$ **equations and Marshak.** For $N = 1$, Eq. (2.3) with $l = 0$: $J\prime + \Sigma_{a}\phi = Q$; with $l = 1$: $\frac{1}{3}\phi\prime + \Sigma_{t}J = 0$, i.e. $J = - D\phi\prime$. With $\psi = \frac{1}{2}(\phi + 3\mu J)$, the partial current entering through the right face is $J^{-} = \int_{- 1}^{0}|\mu|\psi\, d\mu = \frac{\phi}{4} - \frac{J}{2}$. Setting $J^{-} = 0$ gives $J = \phi/2$, i.e. $- D\phi\prime = \phi/2$, the Marshak condition $\phi/2 + D\phi\prime = 0$ used in diff1d and in the DSA solver.

*Program:* `exercises/ex2_1.py` (self-contained; `python3 ex2_1.py`).

{{CODE:python:../lecture_codes/code/exercises/ex2_1.py}}

**2.2 From the generating function.** At $\mu = 1$: $\left( 1 - 2t + t^{2} \right)^{- 1/2} = (1 - t)^{- 1} = \sum t^{l}$, so $P_{l}(1) = 1$. Replacing $\mu \rightarrow - \mu$, $t \rightarrow - t$ leaves the left side unchanged, so $P_{l}( - \mu)( - t)^{l} = P_{l}(\mu)t^{l}$, i.e. $P_{l}( - \mu) = ( - 1)^{l}P_{l}(\mu)$. Differentiating $g = \left( 1 - 2\mu t + t^{2} \right)^{- 1/2}$ in $t$: $\left( 1 - 2\mu t + t^{2} \right)\,\partial_{t}g = (\mu - t)g$. Inserting the series and equating the coefficients of $t^{l}$ gives $(l + 1)P_{l + 1} - 2\mu lP_{l} + (l - 1)P_{l - 1} = \mu P_{l} - P_{l - 1}$, i.e. Eq. (2.2).

*Program:* `exercises/ex2_2.py` (self-contained; `python3 ex2_2.py`).

{{CODE:python:../lecture_codes/code/exercises/ex2_2.py}}

**2.3 Gauss exactness.** Let $p$ have degree $\leq 2N - 1$. Divide by $P_{N}$: $p = qP_{N} + r$ with $\deg q,\deg r \leq N - 1$. Then $\int_{- 1}^{1}p = \int qP_{N} + \int r = \int r$ by orthogonality of $P_{N}$ to all lower-degree polynomials, and $\sum w_{n}p\left( \mu_{n} \right) = \sum w_{n}r\left( \mu_{n} \right)$ because $P_{N}\left( \mu_{n} \right) = 0$; the $N$-point interpolatory rule integrates the degree-$(N - 1)$ polynomial $r$ exactly. A double-Gauss rule applies an $N/2$-point Gauss rule on each half-range; if $\psi$ is a polynomial of degree $\leq N - 2$ on $\lbrack 0,1\rbrack$ then $\mu\psi$ has degree $\leq N - 1 \leq 2(N/2) - 1$ and the half-range moment is exact, *even though* $\psi$ jumps at $\mu = 0$.

*Program:* `exercises/ex2_3.py` (self-contained; `python3 ex2_3.py`).

{{CODE:python:../lecture_codes/code/exercises/ex2_3.py}}

**2.4 Diamond-difference transmission.** With $q = 0$, Eq. (2.8) gives $\psi_{c} = \frac{2\mu/\Delta}{\Sigma_{t} + 2\mu/\Delta}\psi_{in}$ and $\psi_{out} = 2\psi_{c} - \psi_{in} = \frac{1 - \tau/2\mu}{1 + \tau/2\mu}\psi_{in}$. The \[1/1\] Padé approximant of $e^{- x}$ is $(1 - x/2)/(1 + x/2)$: identical with $x = \tau/\mu$. It is second-order accurate for small $x$, but negative for $x > 2$. The step-characteristic scheme uses the exact solution for a flat source, $\psi_{out} = \psi_{in}e^{- x} + \frac{q}{\Sigma_{t}}\left( 1 - e^{- x} \right)$: always positive, first-order accurate in thin cells.

*Program:* `exercises/ex2_4.py` (self-contained; `python3 ex2_4.py`).

{{CODE:python:../lecture_codes/code/exercises/ex2_4.py}}

**2.5 Fourier analysis.** Insert $\phi^{\ell} = \omega^{\ell}e^{i\lambda\Sigma_{t}x}$ into an infinite-medium sweep: $\psi = \frac{c\Sigma_{t}\phi/2}{\Sigma_{t}(1 + i\lambda\mu)}$, and $\int_{- 1}^{1}\psi\, d\mu = c\phi\int_{0}^{1}\frac{d\mu}{1 + \lambda^{2}\mu^{2}} = c\frac{\arctan\lambda}{\lambda}\phi$: Eq. (2.9). With $\Sigma_{t} = 1$ and $A = \arctan\lambda/\lambda$, the sweep gives $\phi^{\ell + 1/2} = cA\,\phi^{\ell}$. The DSA correction solves $\left( \lambda^{2}/3 + 1 - c \right)f = c\left( \phi^{\ell + 1/2} - \phi^{\ell} \right) = c(cA - 1)\phi^{\ell}$ (diffusion operator with $D = 1/3$, $\Sigma_{a} = 1 - c$, applied to the Fourier mode). Hence $\phi^{\ell + 1} = \phi^{\ell + 1/2} + f = \left\lbrack cA - c(1 - cA)/\left( \lambda^{2}/3 + 1 - c \right) \right\rbrack\phi^{\ell}$, Eq. (2.10) \[8, Sec. 2\]. For $c = 1$ it becomes $A - 3(1 - A)/\lambda^{2}$, whose modulus is largest at $\lambda^{*} \approx 2.53$ with value 0.22467: the worst-converging mode is a wavelength of about $2\pi/2.53 \approx 2.5$ mean free paths — neither flat (handled by diffusion) nor rapidly varying (damped by transport).

*Program:* `exercises/ex2_5.py` (self-contained; `python3 ex2_5.py`).

{{CODE:python:../lecture_codes/code/exercises/ex2_5.py}}

**2.6 Case eigenvalue for** $c = 0.8$**.** Solving $1 = 0.8\,\nu_{0}\tanh^{- 1}\left( 1/\nu_{0} \right)$ gives $\nu_{0} = 1.40763$, $1/\nu_{0} = 0.71041$ (mfp$^{- 1}$), against the diffusion value $\sqrt{3(1 - c)} = 0.77460$: diffusion over-estimates the decay rate by 9%. For $c \rightarrow 1$, $\nu_{0} \rightarrow \infty$ and the expansion $\tanh^{- 1}\left( 1/\nu_{0} \right) = 1/\nu_{0} + 1/\left( 3\nu_{0}^{3} \right) + \ldots$ gives $1 - c \approx c/\left( 3\nu_{0}^{2} \right)$, i.e. $1/\nu_{0} \approx \sqrt{3(1 - c)}$: the two agree because long-wavelength transport solutions are diffusive.

*Program:* `exercises/ex2_6.py` (self-contained; `python3 ex2_6.py`).

{{CODE:python:../lecture_codes/code/exercises/ex2_6.py}}

**2.7 Diffusion critical half-thickness of Ua.** $D = 1.0212$ cm, $B^{2} = \left( \nu\Sigma_{f} - \Sigma_{a} \right)/D$, $B = 0.30965$ cm$^{- 1}$. (a) Marshak: $\tan(Ba) = 1/(2DB)$ gives $a = 3.2516$ cm, **13% larger** than the exact 2.872934 cm. (b) Extrapolation distance: $a = \pi/(2B) - 0.7104\lambda_{tr} = 2.8963$ cm, only **0.8% larger**. The transport-corrected extrapolation length \[3, Eq. 5-14\] removes most of the boundary error; the Marshak condition (natural for $P_{1}$, used in our code) is cruder — this explains much of the 9% $k$ error of Table 2.3.

*Program:* `exercises/ex2_7.py` (self-contained; `python3 ex2_7.py`).

{{CODE:python:../lecture_codes/code/exercises/ex2_7.py}}

**2.8 Spherical** $S_{N}$**.** $\frac{\mu}{r^{2}}\partial_{r}\left( r^{2}\psi \right) + \frac{1}{r}\partial_{\mu}\left\lbrack \left( 1 - \mu^{2} \right)\psi \right\rbrack + \Sigma_{t}\psi = q$ (conservative form) \[1, Sec. 4-4\]. The $\mu$-derivative is differenced with angular-redistribution coefficients $\alpha_{n \pm 1/2}$ fixed by requiring that a flat flux be preserved; the sweep in angle starts at $\mu = - 1$, where the redistribution term vanishes. The starting direction is solved as a slab-like equation, then the angular diamond relation $\psi_{n} = \frac{1}{2}\left( \psi_{n - 1/2} + \psi_{n + 1/2} \right)$ advances to the next ordinate. At $r = 0$ the inward-moving flux is reflected.

*Program:* `exercises/ex2_8.py` (self-contained; `python3 ex2_8.py`).

{{CODE:python:../lecture_codes/code/exercises/ex2_8.py}}

## Chapter 3

**3.1 Homogeneous solution and stability of the** $E_{n}$ **recurrence.** The homogeneous recurrence $y_{n + 1} = - \frac{x}{n}y_{n}$ has the solution $y_{n} = \frac{( - x)^{n - 1}}{(n - 1)!}y_{1}$, i.e. $\propto ( - x)^{n}/n!$. An error committed at step $m$ evolves as this homogeneous solution, so in forward recurrence it is multiplied by $\prod_{j = m}^{n - 1}(x/j)$: once $n > x$ every factor is below one and the error decays faster than $E_{n}(x)$ itself (which falls only like $e^{- x}/(x + n)$). Hence $E_{n}$ is the *dominant* solution in the forward direction, and forward recurrence is stable; backward the multipliers $j/x$ exceed one for $j > x$ and the error grows — exactly what the figure of Section 3.6 shows.

*Program:* `exercises/ex3_1.py` (self-contained; `python3 ex3_1.py`).

{{CODE:python:../lecture_codes/code/exercises/ex3_1.py}}

**3.2 Cost of skip-ahead.** Writing $k = \sum_{j}^{}k_{j}2^{j}$ with $\lfloor\log_{2}k\rfloor + 1$ bits, square-and-multiply performs one squaring per bit and one extra multiplication per non-zero bit: at most $2\lceil\log_{2}k\rceil$ products. For $k = 10^{12}$ (40 bits, 13 of them non-zero): 40 squarings + 13 multiplications + 1 final product with $x_{n}$ = 54 modular products, against $10^{12}$ for stepping.

*Program:* `exercises/ex3_2.py` (self-contained; `python3 ex3_2.py`).

{{CODE:python:../lecture_codes/code/exercises/ex3_2.py}}

**3.3 Collision orders needed for** $10^{- 6}$**.** With $T_{n} \approx T_{10}\rho^{\, n - 10}$, $T_{10} = 0.003362$, $\rho = 0.704717$, the tail after $N$ is $T_{N}\rho/(1 - \rho)$. Requiring it below $10^{- 6}$ gives $N \geq 10 + \ln\left\lbrack 10^{- 6}(1 - \rho)/\left( \rho T_{10} \right) \right\rbrack/\ln\rho \approx 35.7$, i.e. **36 collision orders**.

*Program:* `exercises/ex3_3.py` (self-contained; `python3 ex3_3.py`).

{{CODE:python:../lecture_codes/code/exercises/ex3_3.py}}

**3.4 Infinite-medium Neumann series.** A unit isotropic source gives uncollided collision density 1 (per cm³ per source neutron, all neutrons collide eventually); each collision re-emits a fraction $c$, so the $n$-th collision density is $c^{n}$. The total collision density is $\sum c^{n} = 1/(1 - c)$ and $\phi =$ collision density$/\Sigma_{t} = \frac{1}{\Sigma_{t}(1 - c)} = \frac{1}{\Sigma_{a}}$. The series converges because $\rho = c < 1$, the infinite-medium spectral radius of source iteration.

*Program:* `exercises/ex3_4.py` (self-contained; `python3 ex3_4.py`).

{{CODE:python:../lecture_codes/code/exercises/ex3_4.py}}

**3.5 Sturm sequence.** Gaussian elimination without pivoting on the tridiagonal $\mathbf{H} - \lambda\mathbf{I}$ produces pivots $q_{1} = d_{1} - \lambda$, $q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}$. Then $\mathbf{H} - \lambda\mathbf{I} = \mathbf{L}\mathbf{D}\mathbf{L}^{T}$ with $\mathbf{D} = \operatorname{diag}\left( q_{i} \right)$. By Sylvester’s law of inertia $\mathbf{H} - \lambda\mathbf{I}$ and $\mathbf{D}$ have the same number of negative eigenvalues, so the number of negative pivots equals the number of eigenvalues of $\mathbf{H}$ below $\lambda$ — the counting function used for bisection in fd_hydrogen.f90.

*Program:* `exercises/ex3_5.py` (self-contained; `python3 ex3_5.py`).

{{CODE:python:../lecture_codes/code/exercises/ex3_5.py}}

## Chapter 4

**4.1 Asymptotic flux.** For hydrogen ($\alpha = 0$) without absorption, Eq. (4.1) reads $F(E) = \int_{E}^{\infty}F(E\prime)\, dE\prime/E\prime$ for $E$ well below the source. Trying $F = S_{0}/E$: $\int_{E}^{\infty}S_{0}E\prime^{- 2}dE\prime = S_{0}/E$. ✓. With $u = \ln\left( E_{s}/E \right)$, $\phi(u) = E\phi(E) = F(E)E/\Sigma_{t} = S_{0}/\Sigma_{t}$: constant per unit lethargy.

*Program:* `exercises/ex4_1.py` (self-contained; `python3 ex4_1.py`).

{{CODE:python:../lecture_codes/code/exercises/ex4_1.py}}

**4.2 Area conservation and** $I_{\infty}$**.** $\int\psi\, dx = \frac{\xi}{2\sqrt{\pi}}\int\int\frac{e^{- \xi^{2}(x - y)^{2}/4}}{1 + y^{2}}dy\, dx = \int\frac{dy}{1 + y^{2}} \cdot \frac{\xi}{2\sqrt{\pi}}\int e^{- \xi^{2}s^{2}/4}ds = \pi \cdot 1$, independent of $\xi$ (Fubini). Hence $I_{\infty} = \int\sigma_{\gamma}\frac{dE}{E} \approx \frac{\sigma_{0}\Gamma_{\gamma}}{\Gamma E_{0}}\int\psi\, dE = \frac{\sigma_{0}\Gamma_{\gamma}}{\Gamma E_{0}}\frac{\Gamma}{2}\pi = \frac{\pi\sigma_{0}\Gamma_{\gamma}}{2E_{0}} = 128.5$ b, against 128.34 b computed over 4–50 eV (the 0.1% difference is the part of the Lorentzian tail outside the window and the $\sqrt{E_{0}/E}$ factor).

*Program:* `exercises/ex4_2.py` (self-contained; `python3 ex4_2.py`).

{{CODE:python:../lecture_codes/code/exercises/ex4_2.py}}

**4.3 Practical width.** $\Gamma_{p} = \Gamma\sqrt{\sigma_{0}/\sigma_{b}}$: for $\sigma_{b} = 20.6$ b, $\Gamma_{p} = 0.83$ eV; for $\sigma_{b} = 1010.6$ b, $\Gamma_{p} = 0.119$ eV. The energy lost in a collision with U-238 is up to $\left( 1 - \alpha_{U} \right)E_{0} = 0.111$ eV, with hydrogen up to $E_{0} = 6.7$ eV. At low dilution $\Gamma_{p} \gg 0.111$ eV: the absorber is “infinitely heavy” on the scale of the resonance — **WR**. At $\sigma_{d} = 1000$ b, $\Gamma_{p} \approx 0.12$ eV is comparable with the U-238 energy loss: neither limit is exact, and indeed NR and WR bracket the reference in Table 4.1 (0.96865 and 0.96774 against 0.96787). For both, hydrogen scattering is “narrow” ($\Gamma_{p} \ll 6.7$ eV).

*Program:* `exercises/ex4_3.py` (self-contained; `python3 ex4_3.py`).

{{CODE:python:../lecture_codes/code/exercises/ex4_3.py}}

**4.4 Why MC and the deterministic solution must agree.** Both solve Eq. (4.1) exactly for the same cross-section table — Monte Carlo by sampling, the recurrence (4.7) by quadrature converged to $10^{- 6}$; NR and WR change the equation. To resolve a difference of 0.0002 at $3\sigma$ with $p = 0.779$: $\sigma = 6.7 \times 10^{- 5} = \sqrt{p(1 - p)/N}$, so $N \approx 3.9 \times 10^{7}$ histories.

*Program:* `exercises/ex4_4.py` (self-contained; `python3 ex4_4.py`).

{{CODE:python:../lecture_codes/code/exercises/ex4_4.py}}

**4.5 Doppler coefficient.** $\frac{1}{p}\frac{\Delta p}{\Delta T} = \frac{0.90676 - 0.91537}{0.91537 \times 700\ K} = - 1.34 \times 10^{- 5}$ K$^{- 1}$ at $\sigma_{d} = 100$ b: negative, as required for a stable reactor; real fuel adds hundreds of resonances, giving the familiar few pcm/K.

*Program:* `exercises/ex4_5.py` (self-contained; `python3 ex4_5.py`).

{{CODE:python:../lecture_codes/code/exercises/ex4_5.py}}

## Chapter 5

**5.1 Wielandt dominance ratio.** $1/k_{0} = 0.445817$, $1/k_{1} = 1/\left( 0.976k_{0} \right) = 0.456780$, $1/k_{e} = 1/\left( k_{0} + 0.05 \right) = 0.436097$: ${DR}_{W} = (0.445817 - 0.436097)/(0.456780 - 0.436097) = 0.470$. A factor $10^{- 10}$ needs $\ln 10^{- 10}/\ln 0.470 \approx 30$ iterations — Table 5.1 shows 28 (the shift tightens as $k^{(n)}$ converges). Plain power iteration: $\ln 10^{- 10}/\ln 0.976 \approx 948$, against 585 measured, because the stopping test is on $|\Delta k|$, and $k$ — a ratio of integrals — converges faster than the source shape (Section 1.1.4), so the test is met before the source error has fallen by $10^{- 10}$.

*Program:* `exercises/ex5_1.py` (self-contained; `python3 ex5_1.py`).

{{CODE:python:../lecture_codes/code/exercises/ex5_1.py}}

**5.2 GMRES properties.** With $m = 1$, $\phi_{1} = \phi_{0} + y\, r_{0}$ and the residual $r_{0} - yAr_{0}$ is minimised over $y$: the least-squares solution of a one-dimensional problem. In general GMRES minimises over $\mathcal{K}_{m}$, i.e. over all polynomials $p_{m}$ with $p_{m}(0) = 1$: $\parallel r_{m} \parallel = \min \parallel p_{m}(A)r_{0} \parallel$. If $A = I - K$ is diagonalisable with $d$ distinct eigenvalues $\lambda_{i}$, the polynomial $p(z) = \prod_{i}^{}\left( 1 - z/\lambda_{i} \right)$ of degree $d$ annihilates $r_{0}$, so (in exact arithmetic) GMRES terminates in at most $d$ iterations.

*Program:* `exercises/ex5_2.py` (self-contained; `python3 ex5_2.py`).

{{CODE:python:../lecture_codes/code/exercises/ex5_2.py}}

**5.3 AR(1) autocorrelation time.** $\rho(t) = \lambda^{t}$, so $\tau_{int} = \frac{1}{2} + \sum_{t \geq 1}^{}\lambda^{t} = \frac{1}{2} + \frac{\lambda}{1 - \lambda} = \frac{1 + \lambda}{2(1 - \lambda)}$. Blocks of length $B \gg \tau_{int}$ are nearly independent, and the blocked variance of the mean tends to $2\tau_{int}\operatorname{Var}/N$: the plateau height relative to the naive error is $\sqrt{2\tau_{int}}$. At $\delta = 1$, $\sqrt{2 \times 10.2} = 4.5$, matching $1.30 \times 10^{- 3}/2.9 \times 10^{- 4}$.

*Program:* `exercises/ex5_3.py` (self-contained; `python3 ex5_3.py`).

{{CODE:python:../lecture_codes/code/exercises/ex5_3.py}}

**5.4 DSA iteration count independent of** $c$**.** By Eq. (2.10) $\rho_{DSA} \leq 0.2247c < 0.23$ for all $c \leq 1$, so the error falls by at least a factor 4.4 per iteration; $10^{- 8}$ needs at most $\ln 10^{- 8}/\ln 0.23 \approx 13$ iterations whatever $c$ — 10 measured, because the finite slab damps the worst Fourier modes.

*Program:* `exercises/ex5_4.py` (self-contained; `python3 ex5_4.py`).

{{CODE:python:../lecture_codes/code/exercises/ex5_4.py}}

## Chapter 6

**6.1 Truncation errors.** With $r = \tau/\mu$: $e^{- r} = 1 - r + \frac{r^{2}}{2} - \frac{r^{3}}{6} + \ldots$; the step scheme $\frac{1}{1 + r} = 1 - r + r^{2} - r^{3} + \ldots$ differs by $\frac{r^{2}}{2}$; diamond $\frac{1 - r/2}{1 + r/2} = 1 - r + \frac{r^{2}}{2} - \frac{r^{3}}{4} + \ldots$ differs by $\frac{r^{3}}{12}$. Over $T/\tau$ cells the local errors accumulate to $O(r)$ and $O\left( r^{2} \right)$: global orders 1 and 2 (stability lets the errors add rather than multiply).

*Program:* `exercises/ex6_1.py` (self-contained; `python3 ex6_1.py`).

{{CODE:python:../lecture_codes/code/exercises/ex6_1.py}}

**6.2 Bernoulli diagnostics.** With score 1 with probability $p$: $R^{2} = \frac{1 - p}{Np} \approx \frac{1}{Np}$ and $VOV \approx \frac{1}{Np}$. For $p = e^{- 10}$, $N = 2000$: $Np = 0.091$, $R \approx 3.3$, $VOV \approx 11$ — the *expected* values. In Table 6.2 the means are taken over replicas that actually scored (mostly exactly one score), for which $R \approx 1$ and $VOV \approx 1$: the diagnostics are themselves biased when the event is that rare, but both are still ten times the acceptance limit of 0.1.

*Program:* `exercises/ex6_2.py` (self-contained; `python3 ex6_2.py`).

{{CODE:python:../lecture_codes/code/exercises/ex6_2.py}}

**6.3 GCI for diffusion.** With 80, 160, 320 cells: $k = 0.90723218$, $0.90722400$, $0.90722196$; $p = 2.000$, $GCI = 1.25 \times \left| k_{320} - k_{160} \right|/k_{320}/\left( 2^{2} - 1 \right) = 9.4 \times 10^{- 7}$, i.e. a band of $\pm 8.5 \times 10^{- 7}$ in $k$. The exact diffusion eigenvalue 0.90722127 differs from $k_{320}$ by $6.8 \times 10^{- 7}$: inside the band. (The transport value 1.0 is of course far outside: GCI measures discretisation error only.)

*Program:* `exercises/ex6_3.py` (self-contained; `python3 ex6_3.py`).

{{CODE:python:../lecture_codes/code/exercises/ex6_3.py}}

**6.4 Sampling error of a coverage frequency.** A frequency estimated from 1000 independent replicas with true value 0.683 has standard deviation $\sqrt{0.683 \times 0.317/1000} = 0.0147$; the observed 0.660–0.690 lie within $1.6\sigma$ of 0.683. Coverage of 0.096 is $40\sigma$ away: a genuine failure.

*Program:* `exercises/ex6_4.py` (self-contained; `python3 ex6_4.py`).

{{CODE:python:../lecture_codes/code/exercises/ex6_4.py}}

## Chapter 7

**7.1 Code comparison table.** The table has 15 rows $(R,\theta)$ and columns: MCNP F4 (He-3 rate), MCNP F25 (point flux), OpenMC (cell flux and (n,p)), Geant4 (track-length flux), MAVRIC (point detector). Discrepancies above $3\sigma$ are expected from (i) different libraries or missing $S(\alpha,\beta)$ (thermal response), (ii) point versus volume detectors near the block (25 cm detectors are only 5–10 cm from the surface), (iii) the Geant4 reaction count, which includes all `neutronInelastic` channels of He-3 (to be checked against the (n,p) channel only), (iv) MAVRIC’s multigroup data (v7-200n47g) against continuous energy.

*No program:* this exercise is conceptual or needs the production codes of Chapter 7.

**7.2 Count rate.** Count rate $= S \times m \times R_{np}$, where $S$ is the specific neutron emission rate of Cf-252 (about $2.3 \times 10^{6}$ s$^{- 1}$µg$^{- 1}$ \[VERIFY\]), $m = 10$ µg, and $R_{np}$ the computed reactions per source neutron in one detector. For 1% statistics, $10^{4}$ counts are needed, i.e. $t = 10^{4}/\left( SmR_{np} \right)$; for an *assumed* $R_{np} = 10^{- 6}$ (replace it by the computed value) this is $10^{4}/\left( 2.3 \times 10^{6} \times 10 \times 10^{- 6} \right) \approx 435$ s, about 7 minutes.

*Program:* `exercises/ex7_2.py` (self-contained; `python3 ex7_2.py`).

{{CODE:python:../lecture_codes/code/exercises/ex7_2.py}}

**7.3 Symmetry.** In Problem B the geometry (a sphere at the origin) and the source are invariant under rotation, so the flux depends only on $R$; a statistically significant angular variation means a geometry, source-sampling or tally error. Problem A has no rotational symmetry: the lead slab and the cube corners make the flux depend on $\theta$.

*No program:* this exercise is conceptual or needs the production codes of Chapter 7.

**7.4** $k_{1}$ **versus** $k_{eff}$**.** Expanding the uniform Watt source in eigenfunctions, Eq. (1.5), the first generation produces $k_{0}a_{0}S_{0} + \sum k_{n}a_{n}S_{n}$ fission neutrons; the ratio to the source is a weighted mean of $k_{0},k_{1},\ldots$, not $k_{0}$. Iterating — storing the fission sites of generation $g$ as the source of $g + 1$ (e.g. by writing them to a file at `EndOfEventAction` and reading them in `GeneratePrimaries`), with renormalisation and inactive generations — reproduces the power iteration of Chapter 1 and converges to $k_{eff}$.

*Program:* `exercises/ex7_4.py` (self-contained; `python3 ex7_4.py`).

{{CODE:python:../lecture_codes/code/exercises/ex7_4.py}}

**7.5 AmBe source in OpenMC.** Replace `stats.Watt` by `stats.Tabular(energies_eV, probabilities, interpolation='histogram')` from an evaluated AmBe spectrum (ISO 8529); keep `stats.Point` and `stats.Isotropic`; renormalise the per-source results with the AmBe emission rate; note that AmBe also emits 4.4 MeV gamma rays (enable photon transport if the detector is gamma-sensitive) and that the source capsule (steel) should be modelled.

*No program:* this exercise is conceptual or needs the production codes of Chapter 7.

# Appendix B — The Numerov Method for the Hydrogen Atom

**Scheme.** For $u'' = f(r)u$ with $f = l(l + 1)/r^{2} - 2/r - 2E$, Taylor expansion of $u_{i \pm 1}$ and elimination of $u^{(4)}$ through $u^{(4)} = (fu)''$ gives the Numerov recurrence, local error $O\left( h^{6} \right)$, global error $O\left( h^{4} \right)$ \[2, Ch. 8 context; standard\]:

$$u_{i + 1}\left( 1 - \frac{h^{2}f_{i + 1}}{12} \right) = 2u_{i}\left( 1 + \frac{5h^{2}f_{i}}{12} \right) - u_{i - 1}\left( 1 - \frac{h^{2}f_{i - 1}}{12} \right). \tag{B.1}$$

**Shooting.** Integrate outward from $r = 0$ for trial $E$; the $n$-th state with angular momentum $l$ has $n - l - 1$ interior nodes. Bisection on the node count brackets $E_{n}$; the number of sign changes of $u$ on $\left\lbrack 0,R_{\max} \right\rbrack$ jumps by one each time $E$ crosses an eigenvalue (Sturm oscillation theorem).

**The Coulomb singularity — a pitfall.** For $l = 0$, $f(r) \sim - 2/r$, so $f_{0}$ is infinite, but $f(r)u(r) \rightarrow - 2$ because $u \sim r$. A naive start ($u_{0} = 0$, $u_{1} = h$, drop the $f_{0}u_{0}$ term) commits an $O\left( h^{2} \right)$ error in the first step that pollutes the whole solution. The correct start uses the series $u = r^{l + 1}\left( 1 - r/(l + 1) + \ldots \right)$ and keeps the finite limit of $f_{0}u_{0}$:

```text
u1 = h**(l + 1) * (1.0 - h / (l + 1))     # series start
g0 = -2.0 if l == 0 else 0.0               # lim_{r->0} f(r) u(r)
u2 = (2*u1*(1 + 5*h*h*f1/12) + h*h*g0/12) / (1 - h*h*f2/12)
```

**Verification and observed order.** $E_{1}$ for $R_{\max} = 60$:

| $h$                 | **0.08**              | **0.04**              | **0.02**              | **0.01**              | **0.005**              |
|------------|------------|------------|------------|------------|------------|
| naive start: error  | $2.0 \times 10^{- 3}$ | $5.1 \times 10^{- 4}$ | $1.3 \times 10^{- 4}$ | $3.3 \times 10^{- 5}$ | $8.3 \times 10^{- 6}$  |
| series start: error | $7.2 \times 10^{- 6}$ | $4.5 \times 10^{- 7}$ | $2.8 \times 10^{- 8}$ | $1.8 \times 10^{- 9}$ | $1.1 \times 10^{- 10}$ |

Observed orders: **1.97** (naive) and **3.997** (series) against the theoretical 4. The Python and Fortran codes (numerov_h.py, numerov_h.f90) give identical eigenvalues to 10 digits; at $h = 0.01$ the series start is 20 000 times more accurate than the naive start at the same cost.

![Numerov for hydrogen: the singular start degrades a fourth-order method to second order.](media/rId245.png){width=80%}

# Appendix C — Program Listings

All programs are distributed in the accompanying archive `lecture_codes.zip` with the same directory layout. Python 3 (NumPy, SciPy and Matplotlib for the study scripts only); Fortran 90 compiled with `gfortran -O2` (Monte Carlo codes additionally `-ffp-contract=off`).

## C.1 Monte Carlo (Chapter 1)

**Listing —** `mc/rng.py`

{{CODE:python:../lecture_codes/code/mc/rng.py}}

**Listing —** `mc/rng_mod.f90`

{{CODE:fortran:../lecture_codes/code/mc/rng_mod.f90}}

**Listing —** `mc/mc_keff.py`

{{CODE:python:../lecture_codes/code/mc/mc_keff.py}}

**Listing —** `mc/mc_keff.f90`

{{CODE:fortran:../lecture_codes/code/mc/mc_keff.f90}}

**Listing —** `mc/mc_fixed.py`

{{CODE:python:../lecture_codes/code/mc/mc_fixed.py}}

**Listing —** `mc/mc_fixed.f90`

{{CODE:fortran:../lecture_codes/code/mc/mc_fixed.f90}}

**Listing —** `mc/vmc_h.py`

{{CODE:python:../lecture_codes/code/mc/vmc_h.py}}

**Listing —** `mc/vmc_h.f90`

{{CODE:fortran:../lecture_codes/code/mc/vmc_h.f90}}

## C.2 Deterministic (Chapter 2 and Appendix B)

**Listing —** `det/sn_slab.py`

{{CODE:python:../lecture_codes/code/det/sn_slab.py}}

**Listing —** `det/sn_slab.f90`

{{CODE:fortran:../lecture_codes/code/det/sn_slab.f90}}

**Listing —** `det/diff1d.py`

{{CODE:python:../lecture_codes/code/det/diff1d.py}}

**Listing —** `det/diff1d.f90`

{{CODE:fortran:../lecture_codes/code/det/diff1d.f90}}

**Listing —** `det/cp_slab.py`

{{CODE:python:../lecture_codes/code/det/cp_slab.py}}

**Listing —** `det/fd_hydrogen.py`

{{CODE:python:../lecture_codes/code/det/fd_hydrogen.py}}

**Listing —** `det/fd_hydrogen.f90`

{{CODE:fortran:../lecture_codes/code/det/fd_hydrogen.f90}}

**Listing —** `det/numerov_h.py`

{{CODE:python:../lecture_codes/code/det/numerov_h.py}}

**Listing —** `det/numerov_h.f90`

{{CODE:fortran:../lecture_codes/code/det/numerov_h.f90}}

## C.3 Recurrences, resonance, iterations and convergence (Chapters 3–6)

**Listing —** `rec/rec_demo.py`

{{CODE:python:../lecture_codes/code/rec/rec_demo.py}}

**Listing —** `rec/rec_demo.f90`

{{CODE:fortran:../lecture_codes/code/rec/rec_demo.f90}}

**Listing —** `res/resonance.py`

{{CODE:python:../lecture_codes/code/res/resonance.py}}

**Listing —** `res/resonance.f90`

{{CODE:fortran:../lecture_codes/code/res/resonance.f90}}

**Listing —** `iter/iter_demo.py`

{{CODE:python:../lecture_codes/code/iter/iter_demo.py}}

**Listing —** `iter/iter_demo.f90`

{{CODE:fortran:../lecture_codes/code/iter/iter_demo.f90}}

**Listing —** `conv/conv_demo.py`

{{CODE:python:../lecture_codes/code/conv/conv_demo.py}}

**Listing —** `conv/conv_demo.f90`

{{CODE:fortran:../lecture_codes/code/conv/conv_demo.f90}}

## C.4 Production-code inputs (Chapter 7)

**Listing —** `prod/scale/godiva_csas1_xsdrn.inp`

{{CODE:text:../lecture_codes/code/prod/scale/godiva_csas1_xsdrn.inp}}

**Listing —** `prod/scale/cf252_mavric.inp`

{{CODE:text:../lecture_codes/code/prod/scale/cf252_mavric.inp}}

**Listing —** `prod/geant4/CMakeLists.txt`

{{CODE:text:../lecture_codes/code/prod/geant4/CMakeLists.txt}}

**Listing —** `prod/geant4/nsrc.cc`

{{CODE:text:../lecture_codes/code/prod/geant4/nsrc.cc}}

**Listing —** `prod/geant4/include/DetectorConstruction.hh`

{{CODE:text:../lecture_codes/code/prod/geant4/include/DetectorConstruction.hh}}

**Listing —** `prod/geant4/src/DetectorConstruction.cc`

{{CODE:text:../lecture_codes/code/prod/geant4/src/DetectorConstruction.cc}}

**Listing —** `prod/geant4/include/Actions.hh`

{{CODE:text:../lecture_codes/code/prod/geant4/include/Actions.hh}}

**Listing —** `prod/geant4/src/Actions.cc`

{{CODE:text:../lecture_codes/code/prod/geant4/src/Actions.cc}}

**Listing —** `prod/geant4/runA.mac`

{{CODE:text:../lecture_codes/code/prod/geant4/runA.mac}}

# Bibliography

Numbers are used consistently in all chapters. **\[VERIFY\]** marks an item or detail that could not be checked against a primary source while preparing these notes.

\[1\] E. E. Lewis and W. F. Miller, Jr., *Computational Methods of Neutron Transport*, Wiley-Interscience, New York, 1984, ISBN 0-471-09245-2; reprinted by the American Nuclear Society, La Grange Park, IL, 1993, ISBN 0-89448-452-4. Sections cited: 1-5, 1-6, 2-2, 2-4, 3-2, 3-3 (Eqs. 3-36 to 3-44), 3-5, 4-4, 4-6, 5-2, 5-3, 5-6, Ch. 6, 7-3, 7-4, 7-6, 7-7, 7-8.

\[2\] M. H. Kalos and P. A. Whitlock, *Monte Carlo Methods*, 2nd revised and enlarged ed., Wiley-VCH, Weinheim, 2008, ISBN 978-3-527-40760-6. Sections cited: 2.6–2.8, 3.1, 3.3, 3.5, 3.7, 6.1–6.5, 8.1, 9.3.2 (Eq. 9.22).

\[3\] J. J. Duderstadt and L. J. Hamilton, *Nuclear Reactor Analysis*, Wiley, New York, 1976, ISBN 0-471-22363-8. Chapter 4 (Eq. 4-180), Chapter 5 (§IV, Eq. 5-14, pp. 188–200).

\[4\] I. Lux and L. Koblinger, *Monte Carlo Particle Transport Methods: Neutron and Photon Calculations*, CRC Press, Boca Raton, 1991, ISBN 0-8493-6074-9 (e-book ISBN 978-1-351-08328-7). Chapters 3 (direct simulation), 6 (special games), 7 (optimisation of efficiency-increasing techniques).

\[5\] D. J. Griffiths, *Introduction to Quantum Mechanics*, Prentice Hall, Englewood Cliffs, NJ, 1995, ISBN 0-13-124405-1. Section 4.2, Eqs. 4.70, 4.86–4.88, 4.90, Table 4.5.

\[6\] N. Metropolis, A. W. Rosenbluth, M. N. Rosenbluth, A. H. Teller and E. Teller, “Equation of State Calculations by Fast Computing Machines,” *J. Chem. Phys.* 21 (1953) 1087–1092, DOI 10.1063/1.1699114.

\[7\] A. Sood, R. A. Forster and D. K. Parsons, “Analytical Benchmark Test Set for Criticality Code Verification,” *Prog. Nucl. Energy* 42 (2003) 55–106, DOI 10.1016/S0149-1970(02)00098-7; also Los Alamos report LA-13511 (1999). Problems 6, 8, 12, 14.

\[8\] M. L. Adams and E. W. Larsen, “Fast iterative methods for discrete-ordinates particle transport calculations,” *Prog. Nucl. Energy* 40 (2002) 3–159, DOI 10.1016/S0149-1970(01)00023-3.

\[9\] F. W. J. Olver et al. (eds.), *NIST Digital Library of Mathematical Functions*, https://dlmf.nist.gov — Chapter 18 (https://dlmf.nist.gov/18): §§18.2, 18.3, 18.5.12, 18.9.1, 18.9.13, 18.12.11, 18.12.13; §8.19 (generalised exponential integral); §3.5 (Gauss quadrature).

\[10\] A. M. Voloschenko, “P1SA Scheme for Acceleration of Inner Iterations Convergence Consistent with the Weighted Nodal Scheme for Transport Equation in 1D Geometries,” *Proc. M&C 2011*, Rio de Janeiro, Brazil, May 8–12, 2011, LAS/ANS, ISBN 978-85-63688-00-2.

\[11\] F. B. Brown, “On the Use of Shannon Entropy of the Fission Distribution for Assessing Convergence of Monte Carlo Criticality Calculations,” *PHYSOR-2006*, Vancouver, Canada, Sept. 10–14, 2006; Los Alamos report LA-UR-06-3737.

\[12\] K. D. Lathrop, “Ray Effects in Discrete Ordinates Equations,” *Nucl. Sci. Eng.* 32 (1968) 357–369, DOI 10.13182/NSE68-4.

\[13\] J. C. Wagner and A. Haghighat, “Automated Variance Reduction of Monte Carlo Shielding Calculations Using the Discrete Ordinates Adjoint Function,” *Nucl. Sci. Eng.* 128 (1998) 186–208, DOI 10.13182/NSE98-2.

\[14\] P. K. Romano, N. E. Horelik, B. R. Herman, A. G. Nelson, B. Forget and K. Smith, “OpenMC: A state-of-the-art Monte Carlo code for research and development,” *Ann. Nucl. Energy* 82 (2015) 90–97, DOI 10.1016/j.anucene.2014.07.048.

\[15\] S. Agostinelli et al. (Geant4 Collaboration), “Geant4 — a simulation toolkit,” *Nucl. Instrum. Methods Phys. Res. A* 506 (2003) 250–303, DOI 10.1016/S0168-9002(03)01368-8.

\[16\] F. H. Fröhner, “Evaluation of ²⁵²Cf Prompt Fission Neutron Data from 0 to 20 MeV by Watt Spectrum Fit,” *Nucl. Sci. Eng.* 106(3) (1990) \[VERIFY pages and DOI\].

\[17\] *International Handbook of Evaluated Criticality Safety Benchmark Experiments*, NEA/NSC/DOC(95)03, OECD Nuclear Energy Agency, evaluation HEU-MET-FAST-001 (Godiva) \[VERIFY edition, radius and atom densities\].

\[18\] C. J. Werner (ed.), *MCNP Users Manual — Code Version 6.2*, Los Alamos National Laboratory report LA-UR-17-29981, 2017 (Sec. 1.4, execution line; output files OUTP, RUNTPE, MCTAL).

\[19\] W. A. Wieselquist and R. A. Lefebvre (eds.), *SCALE 6.3 User Manual*, Oak Ridge National Laboratory, https://scale-manual.ornl.gov (Ch. 1 Introduction; Ch. 2 CSAS; Ch. 4 MAVRIC; Ch. 12 Installing and running SCALE).

\[20\] W. Gautschi, “Computational Aspects of Three-Term Recurrence Relations,” *SIAM Rev.* 9 (1967) 24–82, DOI 10.1137/1009002.

\[21\] Y. Saad and M. H. Schultz, “GMRES: A Generalized Minimal Residual Algorithm for Solving Nonsymmetric Linear Systems,” *SIAM J. Sci. Stat. Comput.* 7(3) (1986) 856–869, DOI 10.1137/0907058.

\[22\] P. J. Roache, “Perspective: A Method for Uniform Reporting of Grid Refinement Studies,” *J. Fluids Eng.* 116(3) (1994) 405–413, DOI 10.1115/1.2910291.

\[23\] P. D. Lax and R. D. Richtmyer, “Survey of the Stability of Linear Finite Difference Equations,” *Commun. Pure Appl. Math.* 9(2) (1956) 267–293, DOI 10.1002/cpa.3160090206.

\[24\] A. D. Sokal, “Monte Carlo Methods in Statistical Mechanics: Foundations and New Algorithms,” in *Functional Integration: Basics and Applications* (Cargèse 1996), Plenum, New York, 1997 \[VERIFY pages\] — integrated autocorrelation time and the automatic windowing procedure.

\[25\] Geant4 Collaboration, *Book For Application Developers*, Release 11.3 (December 2024), https://geant4.web.cern.ch — Getting Started (main program, user initialization and action classes), Run, User Actions.

\[26\] OpenMC Development Team, *OpenMC User’s Guide*, “Installation and Configuration” and “Troubleshooting”, https://docs.openmc.org.

\[27\] Oak Ridge National Laboratory, “How does SCALE work?” and “Introduction to CSAS” training slides, SCALE 6.3.3 (2025), https://www.ornl.gov/scale-training.
