# Errors found and fixed

**Gallium entered as copper.** In the benchmark the 0.0013752 atoms/b·cm is the gallium that stabilises the δ phase of plutonium, about 1 % by weight. The input had it as `cu`. The effect on $k_{eff}$ is small, but it is not the benchmark composition, so both composition blocks now use `ga`. The density with gallium is 15.61 g/cm³, the benchmark value.

**A biasing block that did nothing.** `read biasing` contained only `windowRatio=3.0`. A window ratio sets the width of weight windows, but without an importance map there are no weight windows, so the line had no effect and Monaco was running analog anyway. The block has been removed. Analog is fine for this geometry. The air sphere covers a fraction

$$\frac{\pi r^{2}}{4\pi d^{2}} = \frac{r^{2}}{4d^{2}} = \frac{6.385^{2}}{4 \times 100^{2}} = 1.0 \times 10^{- 3}$$

of all directions, so about $10^{5}$ of the $10^{8}$ histories reach it and the flux comes out with an error of a few tenths of a per cent. For a detector much further away, or behind a shield, you would add `read definitions` and `read importanceMap` blocks so that MAVRIC can build an importance map with CADIS.

**Checked and left as they were.** The `vol=` values, the boundary sphere, the mesh coverage, the start data, the region number of the tally, `noFissions`, and the library: `v7-200n47g` is a coupled neutron–gamma library, which MAVRIC needs, and KENO uses the same group data, so the two steps are consistent.

**Listing —** `prod/scale/jezebel_mavric/detector.inp`

```{runcode} text
:file: mc/code/prod/scale/jezebel_mavric/detector.inp
:norun:
```
