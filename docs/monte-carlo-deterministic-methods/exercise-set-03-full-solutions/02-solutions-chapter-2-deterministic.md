# Solutions, Chapter 2 — Deterministic methods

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
