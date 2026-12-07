# Chapter 7

**7.1 Code comparison table.** The table has 15 rows $(R,\theta)$ and columns: MCNP F4 (He-3 rate), MCNP F25 (point flux), OpenMC (cell flux and (n,p)), Geant4 (track-length flux), MAVRIC (point detector). Discrepancies above $3\sigma$ are expected from (i) different libraries or missing $S(\alpha,\beta)$ (thermal response), (ii) point versus volume detectors near the block (25 cm detectors are only 5–10 cm from the surface), (iii) the Geant4 reaction count, which includes all `neutronInelastic` channels of He-3 (to be checked against the (n,p) channel only), (iv) MAVRIC’s multigroup data (v7-200n47g) against continuous energy.

*No program:* this exercise is conceptual or needs the production codes of Chapter 7.

**7.2 Count rate.** Count rate $= S \times m \times R_{np}$, where $S$ is the specific neutron emission rate of Cf-252 (about $2.3 \times 10^{6}$ s$^{- 1}$µg$^{- 1}$ \[VERIFY\]), $m = 10$ µg, and $R_{np}$ the computed reactions per source neutron in one detector. For 1% statistics, $10^{4}$ counts are needed, i.e. $t = 10^{4}/\left( SmR_{np} \right)$; for an *assumed* $R_{np} = 10^{- 6}$ (replace it by the computed value) this is $10^{4}/\left( 2.3 \times 10^{6} \times 10 \times 10^{- 6} \right) \approx 435$ s, about 7 minutes.

*Program:* `exercises/ex7_2.py` (self-contained; `python3 ex7_2.py`).

```{runcode} python
:file: mc/code/exercises/ex7_2.py
```

**7.3 Symmetry.** In Problem B the geometry (a sphere at the origin) and the source are invariant under rotation, so the flux depends only on $R$; a statistically significant angular variation means a geometry, source-sampling or tally error. Problem A has no rotational symmetry: the lead slab and the cube corners make the flux depend on $\theta$.

*No program:* this exercise is conceptual or needs the production codes of Chapter 7.

**7.4** $k_{1}$ **versus** $k_{eff}$**.** Expanding the uniform Watt source in eigenfunctions, Eq. (1.5), the first generation produces $k_{0}a_{0}S_{0} + \sum k_{n}a_{n}S_{n}$ fission neutrons; the ratio to the source is a weighted mean of $k_{0},k_{1},\ldots$, not $k_{0}$. Iterating — storing the fission sites of generation $g$ as the source of $g + 1$ (e.g. by writing them to a file at `EndOfEventAction` and reading them in `GeneratePrimaries`), with renormalisation and inactive generations — reproduces the power iteration of Chapter 1 and converges to $k_{eff}$.

*Program:* `exercises/ex7_4.py` (self-contained; `python3 ex7_4.py`).

```{runcode} python
:file: mc/code/exercises/ex7_4.py
```

**7.5 AmBe source in OpenMC.** Replace `stats.Watt` by `stats.Tabular(energies_eV, probabilities, interpolation='histogram')` from an evaluated AmBe spectrum (ISO 8529); keep `stats.Point` and `stats.Isotropic`; renormalise the per-source results with the AmBe emission rate; note that AmBe also emits 4.4 MeV gamma rays (enable photon transport if the detector is gamma-sensitive) and that the source capsule (steel) should be modelled.

*No program:* this exercise is conceptual or needs the production codes of Chapter 7.
