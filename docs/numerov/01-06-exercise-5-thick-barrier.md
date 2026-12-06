# Exercise 5 — Thick barrier

**Question.** Compute $`T`$ for $`V_{0} = 5`$, $`a = 6`$, $`E = 1`$; compare with the WKB estimate $`T \approx e^{- 2\kappa a}`$. What limits the accuracy, and what happens to $`R + T`$?

**Analytical values.** $`\kappa = \sqrt{2\left( V_{0} - E \right)} = 2.82843`$, $`\kappa a = 16.9706`$.

| **Quantity** | **Value** |
|----|---:|
| Exact $`T`$ | 4.653679e-15 |
| WKB $`e^{- 2\kappa a}`$ | 1.817843e-15 |
| Thick-barrier limit $`\frac{16E\left( V_{0} - E \right)}{V_{0}^{2}}e^{- 2\kappa a}`$ | 4.653679e-15 |
| Ratio exact/WKB | 2.560 |

For $`\kappa a \gg 1`$, $`\sinh^{2}(\kappa a) \approx e^{2\kappa a}/4`$ and the exact formula reduces to $`T \approx \frac{16E\left( V_{0} - E \right)}{V_{0}^{2}}e^{- 2\kappa a}`$. The simple WKB exponent captures the **exponential dependence** perfectly but misses the **prefactor** $`16E\left( V_{0} - E \right)/V_{0}^{2} = 2.56`$, which comes from the abrupt (non-WKB) edges of the barrier. The ratio WKB/exact = 0.391 is the same for every thickness $`a \geq 1`$ (table below).

**Numerov results** (corrected edge scheme):

|    **h** |  **T Numerov** | **relative error** |               **R** | **R+T−1** |
|---------:|---------------:|-------------------:|--------------------:|----------:|
|     0.05 | 4.65345430e-15 |            4.8e-05 | 0.99999999999999079 |  −4.6e-15 |
|    0.025 | 4.65366495e-15 |            3.1e-06 | 0.99999999999996469 |  −3.1e-14 |
|   0.0125 | 4.65367840e-15 |            2.0e-07 | 0.99999999999993749 |  −5.8e-14 |
|  0.00625 | 4.65367925e-15 |            1.2e-08 | 1.00000000000018940 |  +1.9e-13 |
| 0.003125 | 4.65367931e-15 |            6.0e-10 | 0.99999999999941325 |  −5.8e-13 |

Thickness scan at $`h = 0.00625`$:

| **a** | **T Numerov** | **T exact** | **relative error** | **WKB/exact** | **R+T−1** |
|------:|--------------:|------------:|-------------------:|--------------:|----------:|
|     1 |    8.9258e-03 |  8.9258e-03 |            6.5e-09 |         0.391 |  −3.8e-11 |
|     2 |    3.1243e-05 |  3.1243e-05 |            7.6e-09 |         0.391 |  −2.8e-13 |
|     4 |    3.8131e-10 |  3.8131e-10 |            9.9e-09 |         0.391 |  −1.4e-15 |
|     6 |    4.6537e-15 |  4.6537e-15 |            1.2e-08 |         0.391 |   1.9e-13 |
|     8 |    5.6796e-20 |  5.6796e-20 |            1.5e-08 |         0.391 |  −4.7e-14 |
|    12 |    8.4597e-30 |  8.4597e-30 |            1.9e-08 |         0.391 |  −5.0e-13 |

**What limits the accuracy?**

- $`T`$ itself is obtained with a *relative* accuracy of $`10^{- 8}`$ even when $`T \sim 10^{- 30}`$. This works because the **backward** integration goes in the stable direction: going from right to left through the barrier the physical solution *grows* like $`e^{\kappa(a - x)}`$, so round-off errors are swamped, and $`T = 1/|A|^{2}`$ is computed directly from a large number ($`|A| = 1.5 \times 10^{7}`$) — never as a small difference.
- The remaining error is the Numerov discretisation error (order 4 in the table), whose relative size grows slowly (linearly) with $`a`$ because the phase/decay-rate error accumulates over the barrier: $`6.5 \times 10^{- 9}`$ at $`a = 1`$ to $`1.9 \times 10^{- 8}`$ at $`a = 12`$.
- The ultimate limit is overflow: $`|A| \sim e^{\kappa a}`$ exceeds $`10^{308}`$ when $`\kappa a > 709`$, i.e. $`a \gtrsim 250`$ here.

**What happens to** $`R + T`$**?** $`R = 1 - 4.65 \times 10^{- 15}`$ cannot be represented more precisely than about $`\pm 10^{- 16}`$ in double precision, and its round-off error ($`10^{- 13}`$–$`10^{- 12}`$: the relative round-off of $`|A|`$ and $`|B|`$, accumulated over thousands of steps) is **larger than** $`T`$ **itself**. $`R + T - 1`$ therefore shows only round-off noise and contains no information about $`T`$. Conclusion: for opaque barriers *never* compute $`T`$ as $`1 - R`$ and never use $`R + T = 1`$ as an accuracy test; compute $`T`$ from the transmitted amplitude.
