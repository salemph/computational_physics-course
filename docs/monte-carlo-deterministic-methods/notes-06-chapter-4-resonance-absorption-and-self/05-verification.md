# 4.5 (e) Verification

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

```{figure} /monte-carlo-deterministic-methods/_img/media-rId146.png
:alt: Doppler broadening of the 6.67 eV capture resonance.
:width: 80%
:align: center

Doppler broadening of the 6.67 eV capture resonance.
```
