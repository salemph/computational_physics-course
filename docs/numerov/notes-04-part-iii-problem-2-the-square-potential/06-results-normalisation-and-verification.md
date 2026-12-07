# Results, normalisation and verification

Transmission for $V_0 = 5$, $a = 1$, $h = 0.01$, corrected scheme:

| E | T Numerov | T exact | \|ΔT\| | R | R + T − 1 |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.0035743425 | 0.0035743427 | 1.8e-10 | 0.99642566 | -9.9e-11 |
| 1.0 | 0.0089257613 | 0.0089257617 | 3.8e-10 | 0.99107424 | -2.5e-10 |
| 2.5 | 0.0446653204 | 0.0446653217 | 1.3e-09 | 0.95533468 | -1.2e-09 |
| 4.0 | 0.1459692940 | 0.1459692993 | 5.3e-09 | 0.85403070 | -4.1e-09 |
| 4.9 | 0.2684067226 | 0.2684067332 | 1.1e-08 | 0.73159327 | -7.5e-09 |
| 5.1 | 0.3037780173 | 0.3037780296 | 1.2e-08 | 0.69622197 | -8.4e-09 |
| 6.0 | 0.4959493199 | 0.4959493430 | 2.3e-08 | 0.50405067 | -1.4e-08 |
| 8.0 | 0.9041154211 | 0.9041154557 | 3.5e-08 | 0.09588455 | -2.5e-08 |
| 9.935 | 0.9999999717 | 0.9999999995 | 2.8e-08 | 0.00000000 | -2.8e-08 |
| 12.0 | 0.9768235598 | 0.9768235914 | 3.2e-08 | 0.02317641 | -2.7e-08 |
| 15.0 | 0.9621790687 | 0.9621791216 | 5.3e-08 | 0.03782090 | -2.7e-08 |

Tunnelling ($E<V_0$) gives small but finite $T$; above the barrier $T$ oscillates and reaches 1 at the resonance $E \approx 9.935$.

```{figure} /numerov/_img/python-p2_wavefunction.png
:alt: Problem 2. Probability density for an incident wave of unit amplitude. For E=2 (tunnelling) the standing-wave pattern on the left shows strong reflection and |psi|^2 decays exponen
:width: 90%
:align: center

Problem 2. Probability density for an incident wave of unit amplitude. For $E=2$ (tunnelling) the standing-wave pattern on the left shows strong reflection and $|\psi|^2$ decays exponentially inside the barrier; for $E=8$ the wave passes almost freely. On the right $|\psi|^2 = T$ is constant (pure travelling wave).
```

```{figure} /numerov/_img/python-p2_transmission.png
:alt: Problem 2. (a) Numerical and analytical transmission coefficients. (b) Absolute error over the whole energy range at h = 0.01.
:width: 100%
:align: center

Problem 2. (a) Numerical and analytical transmission coefficients. (b) Absolute error over the whole energy range at $h = 0.01$.
```

**An important lesson about the flux check.** With the *uncorrected* schemes, $R+T-1$ came out at the $10^{-14}$ level for every $h$, although $T$ itself was wrong by up to $10^{-4}$ (e.g. aligned grid, $h=0.01$, $E=4$: $|\Delta T| = 2.5\times10^{-5}$, $R+T-1 = 5\times10^{-14}$). The reason: the three-term Numerov recursion with real coefficients conserves a discrete Wronskian (Casoratian [11, ch. 2]) *exactly*, so the discrete current is conserved whatever the discretisation error. **$R+T=1$ is a necessary consistency check, not a measure of accuracy.** Accuracy must be measured against the analytical $T$ or by grid refinement. (The corrected scheme couples four points at the two edge nodes and therefore conserves the current only to $O(h^4)$, which is why $R+T-1$ is of the same size as $\Delta T$ in the table above.)
