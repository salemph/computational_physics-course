# Exercise 2 — A better start

**Question.** Use $`\psi_{1} = kh - (kh)^{3}/6`$. Predict, then measure, the global order.

**Prediction.** The exact value is $`\sin kh = kh - (kh)^{3}/6 + (kh)^{5}/120 - \ldots`$, so the start error is $`\delta = (kh)^{5}/120 = O\left( h^{5} \right)`$. From Part I, a start error $`\delta`$ produces a global error $`O(\delta/h) = O\left( h^{4} \right)`$ — the same order as Numerov’s own truncation error. **Predicted global order: 4.** (The first-order start $`\psi_{1} = kh`$ has $`\delta = O\left( h^{3} \right)`$ and gives order 2.)

**Results** ($`k = 2`$, $`X = 10`$):

| **N** | **h** | **error, exact start** | **error, Taylor 1st** | **error, Taylor 3rd** | **ratio (3rd)** |
|---:|---:|---:|---:|---:|---:|
| 25 | 0.400 | 1.554e-02 | 1.144e-01 | 1.647e-02 | — |
| 50 | 0.200 | 1.011e-03 | 2.711e-02 | 1.021e-03 | 16.1 |
| 100 | 0.100 | 6.285e-05 | 6.694e-03 | 6.430e-05 | 15.9 |
| 200 | 0.050 | 3.924e-06 | 1.668e-03 | 4.014e-06 | 16.0 |
| 400 | 0.025 | 2.455e-07 | 4.168e-04 | 2.510e-07 | 16.0 |
| 800 | 0.0125 | 1.533e-08 | 1.042e-04 | 1.567e-08 | 16.0 |
| 1600 | 0.00625 | 9.503e-10 | 2.604e-05 | 9.716e-10 | 16.1 |
| 3200 | 0.003125 | 5.401e-11 | 6.510e-06 | 5.770e-11 | 16.8 |

Fitted orders: exact start 3.99, first-order Taylor 2.02, **third-order Taylor 4.00**.

<figure>
<img src="docs/numerov/media/media/image1.png" style="width:4.2in;height:2.66in" alt="Exercise 2. The third-order Taylor start (triangles, dashed) lies on top of the exact start: the global order 4 is restored." />
<figcaption aria-hidden="true"><p>Exercise 2. The third-order Taylor start (triangles, dashed) lies on top of the exact start: the global order 4 is restored.</p></figcaption>
</figure>

**Answer.** As predicted, the global order is 4. The third-order start adds only about 2 % to the error (the start contribution $`\left| \varepsilon_{3} - \varepsilon_{\text{exact}} \right|`$ is $`1.4 \times 10^{- 6}`$ at $`N = 100`$ against a total of $`6.4 \times 10^{- 5}`$). Rule: *the starting value must be accurate to* $`O\left( h^{5} \right)`$; any Taylor start of order 4 or higher is sufficient.
