# 4.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — the wrong resonance approximation.** NR at $\sigma_{d} = 10$ b gives $p = 0.699$ instead of 0.778: an 8-point error in $p$, i.e. a 36% error in the absorption $1 - p$. In a lattice calculation this would be a reactivity error of several thousand pcm.

**Pitfall 2 — an energy grid that does not resolve the resonance.** The deterministic method needs $\Delta u \ll \Gamma/E_{0} = 0.0037$; with Doppler broadening the line widens, with $T = 0$ it is narrowest. A grid of a few hundred points would miss the peak entirely and *underestimate* absorption at high dilution and *misplace* the self-shielding at low dilution.

**Pitfall 3 — forgetting Doppler broadening.** Using 0 K cross sections at 1000 K overestimates $p$ by up to 0.015 (σ_d = 300 b: 0.95252 vs 0.93717; at 100 b, 0.91953 vs 0.90676) and removes the negative temperature feedback.

**Pitfall 4 — interference and overlapping resonances.** Our model neglects resonance–potential interference and treats one isolated resonance; real U-238 has hundreds of resonances that shadow one another, and multigroup data need corrections for resonance overlap and for spatial (heterogeneous) self-shielding in fuel pins \[3, Ch. 10\].

**Key points to remember.** (1) $p$ is computed exactly by Monte Carlo or by a deterministic slowing-down recurrence in energy — both agree. (2) NR and WR are approximations: WR suits wide, low-lying resonances and low dilution; NR suits high dilution. (3) Self-shielding is strongest at low dilution (little moderator per absorber). (4) Doppler broadening conserves the resonance area but reduces shielding, so $p$ decreases with temperature — a negative feedback. (5) Multigroup codes import all this through Bondarenko self-shielding tables.
