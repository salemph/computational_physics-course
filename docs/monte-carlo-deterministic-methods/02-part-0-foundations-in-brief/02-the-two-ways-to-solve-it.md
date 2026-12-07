# 0.2 The two ways to solve it

|                      | **Deterministic**                                                                     | **Monte Carlo**                                                |
|------------------------|------------------------|------------------------|
| What is approximated | the *equation*: phase space is discretised (energy groups, angles, mesh)              | nothing in the equation; the *answer* is a sample mean         |
| Error                | discretisation (truncation) error, $O\left( h^{p} \right)$, $O\left( N^{- q} \right)$ | statistical, $\sigma \propto N^{- 1/2}$, plus data/model error |
| Output               | the whole solution $\psi$ everywhere                                                  | only the quantities that are tallied                           |
| Geometry             | mesh-bound                                                                            | exact (combinatorial / CSG)                                    |
| Typical failure      | ray effects, negative fluxes, false convergence                                       | undersampling, unconverged source, correlated errors           |

Both families need the same nuclear data; both need verification against problems with known answers. The one-group benchmarks of Sood, Forster and Parsons \[7\] give *exact* transport answers and are used throughout.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId22.png
:alt: What each family discretises: a deterministic method fixes a mesh and a set of directions; Monte Carlo samples positions and directions at random.
:width: 80%
:align: center

What each family discretises: a deterministic method fixes a mesh and a set of directions; Monte Carlo samples positions and directions at random.
```
