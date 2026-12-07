# 1.3 (c) Numerical schemes

The $k$-eigenvalue algorithm is shown in the flowchart of Section 1.1. Its ingredients:

1.  **Generation loop.** $N$ starters; skip $n_{inactive}$ generations; average $n_{active}$.
2.  **History loop.** Free flight (1.3), distance to boundary $d_{b}$ (slab: $(a - x)/\mu$ or $( - a - x)/\mu$; sphere: $d_{b} = - \mathbf{r} \cdot \Omega + \sqrt{\left( \mathbf{r} \cdot \Omega \right)^{2} - \left( r^{2} - R^{2} \right)}$), collision type with one $\xi$.
3.  **Fission bank.** $\lfloor\nu/k_{g - 1} + \xi\rfloor$ sites per fission, so the expected bank size stays $\approx N$; the bank is then resampled to exactly $N$ sites.
4.  **Diagnostics.** $k_{g}$; Shannon entropy $H_{g} = - \sum_{j}^{}p_{j}\log_{2}p_{j}$ of the source over 20 spatial bins \[11\].

The fixed-source code (mc_fixed) follows a normally incident beam through a slab and scores transmission and reflection, in analog or survival-biasing mode. The variational code (vmc_h) is shown below.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId47.png
:alt: Variational Monte Carlo (Metropolis) algorithm as implemented in vmch.py / vmch.f90.
:width: 80%
:align: center

Variational Monte Carlo (Metropolis) algorithm as implemented in vmc_h.py / vmc_h.f90.
```
