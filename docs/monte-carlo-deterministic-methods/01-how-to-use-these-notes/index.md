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
