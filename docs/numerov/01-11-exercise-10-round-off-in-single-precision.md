# Exercise 10 — Round-off in single precision

**Question.** Repeat the $`E_{0}`$ study of Problem 3 in single precision (Fortran `real(4)`) and locate the new optimum $`h`$.

**Theory (prediction).** Total error $`\approx Ah^{4} + B\epsilon/h^{2}`$. Minimising, $`h_{\text{opt}} = (B\epsilon/2A)^{1/6} \propto \epsilon^{1/6}`$ and $`\varepsilon_{\min} \propto \epsilon^{2/3}`$. With $`\epsilon_{\text{single}}/\epsilon_{\text{double}} = 1.19 \times 10^{- 7}/2.22 \times 10^{- 16} = 5.4 \times 10^{8}`$:

- $`h_{\text{opt}}`$ should grow by $`\left( 5.4 \times 10^{8} \right)^{1/6} = 28.5`$;
- $`\varepsilon_{\min}`$ should grow by $`\left( 5.4 \times 10^{8} \right)^{2/3} = 6.6 \times 10^{5}`$.

**Method.** One Fortran source (`ex10_precision.F90`) with the working kind `wp` set by the preprocessor, compiled twice: `-DWP=4` (single) and `-DWP=8` (double). Two-sided Numerov, discrete-Wronskian matching, bisection carried down to machine precision, box $`\lbrack - 6,6\rbrack`$.

**Results.**

|  **N** |     **h** |  **\|E₀−0.5\| single** | **\|E₀−0.5\| double** |
|-------:|----------:|-----------------------:|----------------------:|
|     12 |       1.0 |               4.96e-03 |              4.96e-03 |
|     24 |       0.5 |               2.52e-04 |              2.53e-04 |
|     48 |      0.25 |               1.72e-05 |              1.54e-05 |
| **96** | **0.125** |           **7.63e-06** |              9.56e-07 |
|    192 |    0.0625 |               3.05e-05 |              5.96e-08 |
|    384 |   0.03125 |               1.83e-04 |              3.73e-09 |
|    768 |  0.015625 |              0 (lucky) |              2.32e-10 |
|   1536 | 0.0078125 |              0 (lucky) |          **1.09e-11** |
|   3072 |    0.0039 |               1.53e-03 |              1.46e-11 |
|   6144 |    0.0020 |               8.85e-03 |              5.82e-11 |
|  12288 |   0.00098 |               3.39e-03 |              2.33e-10 |
|  24576 |   0.00049 | fails (no sign change) |              9.31e-10 |
|  49152 |   0.00024 |                  fails |              3.73e-09 |

<figure>
<img src="docs/numerov/media/media/image8.png" style="width:4.2in;height:2.97231in" alt="Exercise 10. Error of E_0 in single and double precision. Right branches: truncation (h^4); left branches: round-off (\propto\epsilon/h^2). The two exact zeros of the single-precision run (triangles) are accidental." />
<figcaption><p>Exercise 10. Error of <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>E</mi><mn>0</mn></msub><annotation encoding="application/x-tex">E_{0}</annotation></semantics></math> in single and double precision. Right branches: truncation (<math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msup><mi>h</mi><mn>4</mn></msup><annotation encoding="application/x-tex">h^{4}</annotation></semantics></math>); left branches: round-off (<math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mo>∝</mo><mi>ϵ</mi><mi>/</mi><msup><mi>h</mi><mn>2</mn></msup></mrow><annotation encoding="application/x-tex">\propto \epsilon/h^{2}</annotation></semantics></math>). The two exact zeros of the single-precision run (triangles) are accidental.</p></figcaption>
</figure>

**Answer.**

- **Single precision:** optimum $`h \approx 0.125`$ ($`N = 96`$, i.e. 8 points per unit length), best error $`7.6 \times 10^{- 6}`$. Below $`h \approx 0.004`$ the matching function is pure noise and the bisection no longer even finds a sign change.
- **Double precision:** optimum $`h \approx 0.008`$, best error $`1.1 \times 10^{- 11}`$; to the left of the optimum the error grows by a factor 4 per halving of $`h`$ — exactly the $`\epsilon/h^{2}`$ law.
- **Comparison with the prediction:** the measured ratio of optimal steps is $`0.125/0.0078 = 16`$ (predicted 28.5 — on a grid of factor-2 steps this is within one step), and the ratio of minimum errors is $`7.6 \times 10^{- 6}/1.1 \times 10^{- 11} = 7 \times 10^{5}`$ (predicted $`6.6 \times 10^{5}`$). The $`\epsilon^{2/3}`$ law is confirmed remarkably well.
- The two runs coincide for $`h \geq 0.5`$: there the truncation error dominates and precision is irrelevant.
- The two “exact” single-precision results ($`E_{0} = 0.5`$ exactly at $`N = 768,1536`$) are accidents of rounding to the nearest representable float and must not be mistaken for convergence — a good reason to always look at the *trend* of the error, not individual values.

**Practical lesson.** In single precision Numerov cannot deliver more than about 5 significant digits, whatever the grid; refining beyond $`h \approx 0.1`$ makes the result *worse*. Scientific Numerov codes should always use double precision, and Richardson extrapolation from two moderately fine grids is preferable to brute-force refinement.
