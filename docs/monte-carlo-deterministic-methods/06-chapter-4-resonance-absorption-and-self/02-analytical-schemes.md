# 4.2 (b) Analytical schemes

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
