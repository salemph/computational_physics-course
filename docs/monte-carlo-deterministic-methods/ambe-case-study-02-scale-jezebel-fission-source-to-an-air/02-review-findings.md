# Review findings

The input was checked against the geometry and the numbers it implies:

-   **Containment.** Sphere 53 spans $-57 \le x \le 171$ cm and $|y|,|z| \le 114$ cm; Jezebel ($|x| \le 6.4$) and the detector ($93.6 \le x \le 106.4$) are inside. ✓
-   **Mesh.** The grid half-width 7 cm exceeds the radius 6.385 cm. ✓
-   **Region numbering.** Region 2 of unit 1 is the second `media` card, the air sphere. ✓
-   **Biasing.** The `read biasing` block contains only `windowRatio=3.0`. Without a `read importanceMap` block there are no weight windows, so this line has no effect and Monaco runs **analog**. This is acceptable: the detector subtends a fraction
$$\frac{\pi r^{2}}{4\pi d^{2}} = \frac{r^{2}}{4d^{2}} = \frac{6.385^{2}}{4 \times 100^{2}} = 1.0 \times 10^{- 3}$$
of the leaking neutrons, so about $10^{5}$ of the $10^{8}$ histories cross it and the flux has a relative error of a few tenths of a per cent. For a detector further away or behind a shield, add `read definitions` (location, response, `gridGeometry`) and `read importanceMap` (adjoint source at the detector) to run CADIS, as in the MAVRIC manual.
-   **Gallium entered as copper.** In the ICSBEP evaluation PU-MET-FAST-001, 0.0013752 atoms/b·cm is the number density of **gallium**; the input uses `cu` at that density. The effect on $k_{eff}$ is small (about 1 wt % of a medium-mass element in a fast spectrum), but it is a deviation from the benchmark model: use `ga` (or `ga-69`/`ga-71` in the natural ratio 60.1/39.9) if your library provides it \[VERIFY\], or state the substitution when quoting $k_{eff}$.
-   **Library.** `v7-200n47g` is a coupled neutron–gamma library, as MAVRIC requires; KENO uses the same multigroup data, so the two stages are consistent.
-   **To verify for your SCALE version** \[VERIFY\]: the names of the mesh-tally and mesh-source files (`fissionSource.3dmap`, `fissionSource.msm`) and the meaning of the three MT2MSM options.

**Listing —** `prod/scale/jezebel_mavric/detector.inp`

```{runcode} text
:file: mc/code/prod/scale/jezebel_mavric/detector.inp
:norun:
```
