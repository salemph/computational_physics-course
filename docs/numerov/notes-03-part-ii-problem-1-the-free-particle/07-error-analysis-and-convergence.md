# Error analysis and convergence

```{figure} /numerov/_img/python-p1_convergence.png
:alt: Problem 1, convergence. (a) Global error of the free-particle integration: slope 4 with the exact start, slope 2 with the Taylor start. (b) Relative error of E1, E2, E3 in the box:
:width: 100%
:align: center

Problem 1, convergence. (a) Global error of the free-particle integration: slope 4 with the exact start, slope 2 with the Taylor start. (b) Relative error of $E_1, E_2, E_3$ in the box: slope 4 until the round-off floor near $10^{-10}$ is reached.
```

Observations:

* The eigenvalue errors fall with fitted orders 3.90, 4.00, 4.00 for $n = 1,2,3$.
* For $E_1$ the error stops decreasing below $h \approx 3\times10^{-3}$ and then grows slightly: this is the **round-off floor** (fault no. 8).
* **Richardson extrapolation** from $N=40$ and $N=80$: $E(h)=4.934801417973$, $E(h/2) = 4.934802151642$ give $E_R = 4.934802200554$, error $9\times10^{-12}$ — better than a direct calculation with 16 times more points.
