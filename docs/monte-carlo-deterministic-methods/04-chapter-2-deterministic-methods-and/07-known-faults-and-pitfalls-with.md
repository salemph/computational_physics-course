# 2.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — full-range quadrature at vacuum boundaries.** Demonstrated above: Gauss–Legendre $S_{128}$ is worse than double-Gauss $S_{16}$ in a thin slab. Use half-range sets for slabs with free surfaces.

**Pitfall 2 — negative fluxes from diamond difference.** For a source-free cell the DD transmission factor turns negative for $\tau > 2\mu$ (figure). In a deep-penetration shield with coarse cells, negative angular — and occasionally scalar — fluxes appear and can even drive the iteration unstable. Remedies: refine the mesh near grazing directions, use the set-to-zero fix-up (implemented as an option in sn_slab.py; it conserves particles but is non-linear and loses second-order accuracy) or switch to linear-discontinuous or step-characteristic schemes \[1, Sec. 3-3\].

```{figure} /monte-carlo-deterministic-methods/_img/media-rId113.png
:alt: Pitfall: the diamond-difference transmission factor becomes negative in optically thick cells.
:width: 80%
:align: center

Pitfall: the diamond-difference transmission factor becomes negative in optically thick cells.
```

**Pitfall 3 — ray effects** \[12\], \[1, Sec. 4-6\]. A small isotropic source in a 20 cm × 20 cm pure absorber ($\Sigma = 0.05$ cm$^{- 1}$), computed with a 2-D $S_{N}$ sweep (Python, illustrative): with 32 directions the flux on a circle of radius 7 cm, which should be constant, varies between 0 and 3.9 times its mean, and the coarse quadrature even produces negative DD values; 192 directions reduce but do not remove the ripple. Ray effects are worst for localised sources in weakly scattering media — exactly the Cf-252 detector problem of Chapter 7. Remedies: higher order, rotated or randomised quadratures, a first-collision source computed by ray tracing (our beam solver), or Monte Carlo.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId116.png
:alt: Pitfall: ray effects in 2-D SN (log₁₀ scalar flux and flux on a circle).
:width: 80%
:align: center

Pitfall: ray effects in 2-D S_N (log₁₀ scalar flux and flux on a circle).
```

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
