# Error analysis and convergence

| h | misaligned E=2 | aligned V₀/2 E=2 | corrected E=2 | misaligned E=8 | aligned V₀/2 E=8 | corrected E=8 |
|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 8.9e-05 | 1.3e-04 | 8.4e-06 | 3.3e-03 | 6.1e-03 | 3.1e-04 |
| 0.05 | 2.3e-05 | 3.9e-05 | 5.4e-07 | 8.0e-04 | 1.6e-03 | 2.1e-05 |
| 0.025 | 5.7e-06 | 1.1e-05 | 3.4e-08 | 2.0e-04 | 3.9e-04 | 1.3e-06 |
| 0.0125 | 1.4e-06 | 2.8e-06 | 2.2e-09 | 5.0e-05 | 9.9e-05 | 8.5e-08 |
| 0.00625 | 3.6e-07 | 7.0e-07 | 1.4e-10 | 1.2e-05 | 2.5e-05 | 5.3e-09 |
| 0.003125 | 8.9e-08 | 1.8e-07 | 7.9e-12 | 3.1e-06 | 6.2e-06 | 3.2e-10 |
| 0.0015625 | 2.2e-08 | 4.4e-08 | 5.2e-12 | 7.8e-07 | 1.6e-06 | 5.9e-12 |
| **order** | **1.99** | **1.90** | **3.98** | **2.01** | **1.98** | **3.96** |

```{figure} /numerov/_img/python-p2_convergence.png
:alt: Problem 2, convergence of T. A step in the potential reduces Numerov to second order whether or not the edge lies on a node; only the corrected treatment restores the fourth order 
:width: 100%
:align: center

Problem 2, convergence of $T$. A step in the potential reduces Numerov to second order whether or not the edge lies on a node; only the corrected treatment restores the fourth order (slope 4), until the round-off floor.
```

Conclusions: (i) a discontinuous potential is the most common way to lose the advertised accuracy of Numerov without noticing; (ii) simply placing the edge on a node and using $V_0/2$ does **not** help; (iii) with the one-sided-potential rule and the $h^3$ jump term the method is again fourth order, and at $h = 0.0125$ it is about 600 times more accurate than the naive scheme.
