# 2.8 Error analysis and convergence

```{figure} /special-functions/_img/python-ch2_partA_errors.png
:alt: (a) P40(x): the explicit sum loses accuracy away from x=0, the Bonnet recurrence does not. (b) Gauss–Legendre converges exponentially for e^x (machine precision with 8 nodes) and f
:width: 100%
:align: center

(a) $P_{40}(x)$: the explicit sum loses accuracy away from $x=0$, the Bonnet recurrence does not. (b) Gauss–Legendre converges exponentially for $e^x$ (machine precision with 8 nodes) and for the Runge function $1/(1+25x^2)$ (more slowly, because of the poles at $\pm i/5$), algebraically for $|x|^3$; the trapezoid rule converges only as $n^{-2}$ [23].
```

| N | h | m=0 first nodes | m=0 θ_s=0.4 | m=1 first nodes | m=1 θ_s=0.4 | m=2 first nodes | m=2 θ_s=0.4 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 0.157 | 1.44e-02 | 5.01e-04 | 2.84e-04 | 3.74e-04 | 1.65e-03 | 1.78e-03 |
| 40 | 0.0785 | 1.63e-02 | 6.88e-05 | 1.90e-04 | 2.03e-05 | 1.06e-04 | 1.06e-04 |
| 80 | 0.0393 | 1.70e-02 | 5.10e-06 | 5.60e-05 | 1.21e-06 | 6.93e-06 | 6.56e-06 |
| 160 | 0.0196 | 1.72e-02 | 3.49e-07 | 1.46e-05 | 7.30e-08 | 4.53e-07 | 4.09e-07 |
| 320 | 0.00982 | 1.73e-02 | 2.08e-08 | 3.69e-06 | 4.64e-09 | 2.95e-08 | 2.56e-08 |
| 640 | 0.00491 | 1.73e-02 | 1.40e-09 | 9.26e-07 | 2.83e-10 | 1.92e-09 | 1.59e-09 |
| 1280 | 0.00245 | 1.74e-02 | 9.75e-11 | 2.32e-07 | 2.00e-11 | 1.26e-10 | 1.04e-10 |
| **order** | | **0.0** | **3.9** | **1.9** | **4.0** | **3.9** | **4.0** |

```{figure} /special-functions/_img/python-ch2_convergence.png
:alt: The start fault in the angular equation: with the start at the first grid nodes the order is min(4,2m) — no convergence at all for m=0; the Frobenius start at fixed thetas gives or
:width: 72%
:align: center

The start fault in the angular equation: with the start at the first grid nodes the order is $\min(4,2m)$ — no convergence at all for $m=0$; the Frobenius start at fixed $\theta_s$ gives order 4 for every $m$.
```

This table is the clearest illustration of the start fault of Part 0: for $m=0$ the error is $1.7\times10^{-2}$ *whatever the step* — a calculation that looks perfectly converged in $h$ and is wrong in the second digit. Only a comparison with the exact result or a change of start strategy reveals it.
