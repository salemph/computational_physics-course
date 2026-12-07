# 3.8 Error analysis and convergence

```{figure} /special-functions/_img/python-ch3_partA_errors.png
:alt: (a) The power series for J0 loses accuracy like e^x. (b) Forward recurrence explodes for n > x; Miller's backward recurrence does not. (c) Convergence of Miller's algorithm with th
:width: 100%
:align: center

(a) The power series for $J_0$ loses accuracy like $e^x$. (b) Forward recurrence explodes for $n > x$; Miller's backward recurrence does not. (c) Convergence of Miller's algorithm with the start index $M$ and of the trapezoid rule with the number of panels $K$ for $J_5(10)$: both geometric; the trapezoid rule reaches machine precision with $K\approx20$.
```

| N | m=0 first nodes | m=0 r_s=1/8 | m=1 first nodes | m=1 r_s=1/8 | m=2 first nodes | m=2 r_s=1/8 |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 1.25e-02 | 3.51e-04 | 2.34e-04 | 4.42e-07 | 1.22e-04 | 1.17e-04 |
| 40 | 1.27e-02 | 5.90e-05 | 6.85e-05 | 1.71e-06 | 7.99e-06 | 7.35e-06 |
| 80 | 1.28e-02 | 4.44e-06 | 1.79e-05 | 1.33e-07 | 5.23e-07 | 4.60e-07 |
| 160 | 1.29e-02 | 3.06e-07 | 4.51e-06 | 9.23e-09 | 3.41e-08 | 2.88e-08 |
| 320 | 1.29e-02 | 2.01e-08 | 1.13e-06 | 6.07e-10 | 2.22e-09 | 1.81e-09 |
| 640 | 1.29e-02 | 1.27e-09 | 2.83e-07 | 4.25e-11 | 1.31e-10 | 1.02e-10 |
| 1280 | 1.30e-02 | 7.57e-11 | 7.08e-08 | 2.19e-12 | 1.08e-11 | 1.08e-11 |
| **order** | **0.0** | **3.9** | **2.0** | **3.8** | **4.0** | **4.0** |

```{figure} /special-functions/_img/python-ch3_convergence.png
:alt: The start fault for the circular well: identical behaviour to the angular equation (order min(4,2m)), cured by the Frobenius start at a fixed radius.
:width: 72%
:align: center

The start fault for the circular well: identical behaviour to the angular equation (order $\min(4,2m)$), cured by the Frobenius start at a fixed radius.
```

At $N=20$ the $m=1$ entry with $r_s = 1/8$ ($4.4\times10^{-7}$) is accidentally small (errors of opposite sign cancel); the asymptotic $h^4$ behaviour starts at $N=40$. **Richardson** [24] ($m=0$): $E(1/160) = 2.891592675486$, $E(1/320) = 2.891592961368$, $E_R = 2.891592980427$, error $1.0\times10^{-9}$ — a factor 20 better than the finer grid.
