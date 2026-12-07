# 7.2 OpenMC (Python API) \[14\]

OpenMC builds the model as Python objects and writes XML; the file `build_models.py` creates both problems.

| **Function / object**        | **What it does**                                                                                                                                                                                                                                                                                                     |
|------------------------------------|------------------------------------|
| `detector_cells(he3, outer)` | builds the 15 `openmc.Sphere` surfaces and `openmc.Cell`s; appends the outside half-space of each sphere to the list that defines the surrounding air / void cell, so that detectors are cut out of it                                                                                                               |
| `he3_material()`             | `openmc.Material` with nuclide `He3`, density in atom/b-cm                                                                                                                                                                                                                                                           |
| `problem_a()`                | polyethylene (`add_element('H',2)`, `add_element('C',1)`, `add_s_alpha_beta('c_H_in_CH2')`), lead, air; the cube and slab as `RectangularParallelepiped` regions; `Settings(run_mode='fixed source')`; `IndependentSource` with `stats.Point`, `stats.Isotropic`, `stats.Watt(a=1.025e6, b=2.926e-6)` — **eV units** |
| `problem_b()`                | HEU material with `set_density('sum')`; `Settings(run_mode='eigenvalue', particles=10000, batches=300, inactive=50)`; Shannon-entropy mesh over the core for source-convergence checks                                                                                                                               |
| `add_tallies()`              | cell filter on detectors with scores `flux` and `(n,p)`; energy-binned spectra; a $220 \times 220$ mesh tally of the flux in the $z = 0$ plane                                                                                                                                                                       |
| `report()`                   | reads the statepoint, prints flux, relative error and He-3(n,p) rate for each $(R,\theta)$, and $k_{eff}$                                                                                                                                                                                                            |

**Listing —** `prod/openmc/build_models.py`

```{runcode} python
:file: mc/code/prod/openmc/build_models.py
:norun:
```
