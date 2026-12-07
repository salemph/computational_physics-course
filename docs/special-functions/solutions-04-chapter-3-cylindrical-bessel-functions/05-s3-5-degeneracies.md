# S3.5 — Degeneracies

The first ten levels $E = j_{m,s}^2/2$ of the disc are 2.8916 (0,1), 7.3410 (1,1), 13.1873 (2,1), 15.2356 (0,2), 20.3532 (3,1), 24.6092 (1,2), 28.7915 (4,1), 35.4250 (2,2), 37.4435 (0,3), 38.4695 (5,1), each with $g = 1$ for $m = 0$ and $g = 2$ ($\pm m$) otherwise: 17 states. A square of the same area $\pi$ has $E = \pi(n_x^2+n_y^2)/2$: 3.1416 (1), 7.8540 (2), 12.566 (1), 15.708 (2), 20.420 (2), 26.704 (2), 28.274 (1), 31.416 (2), 39.270 (2), 40.841 (2): also 17 states. The circle's degeneracies come from rotational symmetry; the square's from the exchange $n_x\leftrightarrow n_y$ plus accidental ones ($1^2+7^2 = 5^2+5^2$). Both obey Weyl's law $N(E) \approx \text{Area}\times E/2\pi$ on average.

```{runcode} python
:file: special-functions/exercises/ch3_ex5.py
```
