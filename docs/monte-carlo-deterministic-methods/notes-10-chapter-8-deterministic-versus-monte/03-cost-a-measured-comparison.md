# 8.3 Cost: a measured comparison

For Ua-1-0-SL (one group, one dimension) we measured wall-clock time against the error in $k$ for the Fortran codes (process start-up included):

| **Method**             | **settings**                | **error in** $k$           | **time (s)** |
|------------------|------------------|------------------|------------------|
| Monte Carlo            | $N = 1000$ × 200 active     | $2.2 \times 10^{- 3}$ (1σ) | 0.031        |
| Monte Carlo            | $N = 64\, 000$ × 200 active | $3.3 \times 10^{- 4}$ (1σ) | 1.76         |
| $S_{8}$-DG, 40 cells   |                             | $8.0 \times 10^{- 5}$      | 0.003        |
| $S_{16}$-DG, 320 cells |                             | $1.9 \times 10^{- 7}$      | 0.033        |
| $S_{32}$-DG, 640 cells |                             | $5 \times 10^{- 8}$        | 0.13         |

```{figure} /monte-carlo-deterministic-methods/_img/media-rId228.png
:alt: Cost against accuracy for the one-group slab: the deterministic method is several orders of magnitude cheaper in 1-D.
:width: 80%
:align: center

Cost against accuracy for the one-group slab: the deterministic method is several orders of magnitude cheaper in 1-D.
```

To match the $S_{16}$ accuracy of $2 \times 10^{- 7}$ Monte Carlo would need $\left( 3.3 \times 10^{- 4}/2 \times 10^{- 7} \right)^{2} \approx 3 \times 10^{6}$ times more histories — about two months on one core. **In one dimension, with one group, deterministic methods win by six or more orders of magnitude.**

Why does the picture reverse in real reactor and shielding problems? Count unknowns. A 3-D $S_{N}$ calculation with $10^{7}$ cells, 300 groups and $S_{16}$ (288 directions) carries $\sim 10^{12}$ angular-flux unknowns, plus memory and meshing of every pin and detector; the deterministic cost grows with the *size of phase space*, whatever the question. The Monte Carlo cost depends on the *question*: an integral quantity such as $k_{eff}$ to $10^{- 4}$ needs $\sim 10^{8}$ histories regardless of geometric detail, in continuous energy and exact geometry. The cross-over in favour of Monte Carlo occurs when geometric complexity, continuous-energy physics or the need to avoid any discretisation dominates — which is the case for most criticality-safety and many detector problems.
