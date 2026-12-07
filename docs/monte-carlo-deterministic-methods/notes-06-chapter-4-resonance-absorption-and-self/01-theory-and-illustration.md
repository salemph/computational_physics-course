# 4.1 (a) Theory and illustration

**Slowing down in an infinite medium.** For elastic scattering on a nucleus of mass number $A$, a neutron of energy $E\prime$ emerges uniformly distributed in $\lbrack\alpha E\prime,E\prime\rbrack$, $\alpha = (\frac{A - 1}{A + 1})^{2}$ ($\alpha = 0$ for hydrogen). The collision density $F(E) = \Sigma_{t}\phi$ then satisfies \[3, Eqs. 8-44, 8-99\]

$$F(E) = \sum_{j}^{}{\int_{E}^{E/\alpha_{j}}\frac{\Sigma_{s,j}(E\prime)}{\Sigma_{t}(E\prime)}}\,\frac{F(E\prime)\, dE\prime}{\left( 1 - \alpha_{j} \right)E\prime} + S(E),\quad\quad p = 1 - \int\frac{\Sigma_{\gamma}(E)}{\Sigma_{t}(E)}F(E)\, dE. \tag{4.1}$$

Without absorption and with hydrogen alone, $F = S_{0}/E$: the flux per unit lethargy is flat \[3, Eqs. 8-12, 8-13\]. A resonance depresses the flux where the cross section is large — **energy self-shielding** \[3, Fig. 8-3\]: the absorber partly hides itself from the neutrons.

**The single-level Breit–Wigner resonance.** For an isolated s-wave resonance at $E_{0}$ with neutron and radiative widths $\Gamma_{n}$, $\Gamma_{\gamma}$ ($\Gamma = \Gamma_{n} + \Gamma_{\gamma}$) \[3, Eq. 8-70\]:

$$\sigma_{\gamma}(E) = \sigma_{0}\frac{\Gamma_{\gamma}}{\Gamma}\sqrt{\frac{E_{0}}{E}}\;\psi(x,\xi),\quad\quad\sigma_{n,r}(E) = \sigma_{0}\frac{\Gamma_{n}}{\Gamma}\psi(x,\xi),\quad\quad x = \frac{2\left( E - E_{0} \right)}{\Gamma}, \tag{4.2}$$

$$\psi(x,\xi) = \frac{\xi}{2\sqrt{\pi}}\int_{- \infty}^{\infty}\frac{\exp\left\lbrack - \xi^{2}(x - y)^{2}/4 \right\rbrack}{1 + y^{2}}\, dy,\quad\quad\xi = \frac{\Gamma}{\Delta},\quad\Delta = \sqrt{\frac{4E_{0}kT}{A}}, \tag{4.3}$$

with $\sigma_{0} = 2.6056 \times 10^{6}(\frac{A + 1}{A})^{2}\frac{g\Gamma_{n}}{E_{0}\Gamma}$ b ($E$ in eV). At $T = 0$, $\psi = 1/\left( 1 + x^{2} \right)$ (a Lorentzian); thermal motion of the absorber nuclei broadens it into a Voigt profile — **Doppler broadening** — lowering the peak but conserving the area. We use the U-238 resonance at $E_{0} = 6.674$ eV with $\Gamma_{n} = 1.476$ meV, $\Gamma_{\gamma} = 23.0$ meV, potential scattering $\sigma_{p} = 10.6$ b \[VERIFY these parameters against an evaluated data file such as ENDF/B-VIII.0\], giving $\sigma_{0} = 23\, 742$ b. Resonance–potential interference is neglected.

**The mixture.** One U-238 atom per $N_{H}/N_{U}$ hydrogen atoms; the *dilution* $\sigma_{d} = N_{H}\sigma_{H}/N_{U}$ (barns per absorber atom) measures how much moderator scattering accompanies each absorber. Source: neutrons born at 50 eV; a neutron that slows below 4 eV has escaped.
