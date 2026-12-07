# 7.5 SCALE \[19\]

SCALE supplies **both** families of methods in one package, which makes it ideal for Chapter 8:

| **Input**                | **Sequence**                     | **Method**                                                                                                                                                            |
|------------------------|------------------------|------------------------|
| `godiva_csas6.inp`       | CSAS6 → KENO-VI                  | continuous-energy Monte Carlo $k$-eigenvalue (`ce_v7.1`); `gen=350 npg=10000 nsk=50`                                                                                  |
| `godiva_csas1_xsdrn.inp` | CSAS1 → XSDRNPM                  | **deterministic** 1-D spherical $S_{16}$, 252 groups — the same sphere solved with discrete ordinates                                                                 |
| `cf252_mavric.inp`       | MAVRIC = Denovo + CADIS + Monaco | **hybrid**: a 3-D $S_{N}$ adjoint (Denovo) for the hardest detector builds weight windows and a biased source (CADIS \[13\]); Monaco then runs multigroup Monte Carlo |

Composition lines read `nuclide mixture 0 atom-density temperature end` (or `name mixture den=ρ 1.0 T end`). KENO-VI geometry uses `sphere`, `cuboid`, `media mixture bias regions` and `boundary`. In MAVRIC the `definitions` block holds detector `location`s, the He-3 (n,p) `response`, the Watt `distribution` and the Denovo `gridGeometry`; `importanceMap` points the adjoint source at detector 11 ($R = 100$ cm, $\theta = 0{^\circ}$, behind the lead), the deepest-penetration tally.

**Listing —** `prod/scale/godiva_csas6.inp`

```{runcode} text
:file: mc/code/prod/scale/godiva_csas6.inp
:norun:
```

The MAVRIC and XSDRNPM inputs are listed in Appendix C.
