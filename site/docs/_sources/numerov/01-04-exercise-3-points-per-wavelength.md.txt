# Exercise 3 — Points per wavelength

**Question.** For the box ($`L = 1`$), find the smallest $`N`$ that gives $`E_{10}`$ with relative error below $`10^{- 6}`$; express it as points per wavelength and compare with the rule of thumb.

**Theory (prediction).** In the box, $`\sin\left( k_{h}x \right)`$ with the *discrete* wave number $`k_{h}`$ satisfies the Numerov recursion exactly and vanishes at $`x = 0`$ and $`x = L`$ when $`k_{h} = n\pi/L`$. Hence the numerical eigenvalue obeys $`k_{h}(E) = n\pi/L`$ exactly. Using the dispersion relation of Part I, $`k_{h} = k\left\lbrack 1 + (kh)^{4}/480 \right\rbrack`$, the numerical $`k`$ is too small by the factor $`1 - (kh)^{4}/480`$ and, since $`E \propto k^{2}`$,

$$
\frac{E_{n}^{\text{num}} - E_{n}}{E_{n}} \approx - \frac{(kh)^{4}}{240},\quad\quad kh = \frac{2\pi}{P},
$$python

where $`P = \lambda/h`$ is the number of grid points per wavelength. Setting this equal to $`10^{- 6}`$:

$$
P = \frac{2\pi}{\left( 240 \times 10^{- 6} \right)^{1/4}} = \frac{2\pi}{0.1245} \approx 50.5.
$$

The numerical energy is always **below** the exact one (as in the table of Problem 1).

**Results.** For $`n = 10`$ the wavelength is $`\lambda = 2L/n = 0.2`$.

|   **N** |    **kh** | **relative error of** $`E_{10}`$ |      ``` math
                                                            (kh)^{4}/240
                                                                    ``` |
|--------:|----------:|---------------------------------:|-------------:|
|      40 |     0.785 |                        1.622e-03 |    1.585e-03 |
|     100 |     0.314 |                        4.074e-05 |    4.059e-05 |
|     200 |     0.157 |                        2.539e-06 |    2.537e-06 |
|     252 |     0.125 |                        1.007e-06 |            — |
| **254** | **0.124** |                    **9.757e-07** |    9.751e-07 |

$`N_{\min} = 254`$, i.e. $`h = 0.00394`$, **50.8 points per wavelength**. The same criterion is independent of $`n`$, as the theory says:

| **n** | **N_min** | **points per wavelength** |
|------:|----------:|--------------------------:|
|     1 |        26 |                      52.0 |
|     2 |        52 |                      52.0 |
|     5 |       128 |                      51.2 |
|    10 |       254 |                      50.8 |
|    20 |       506 |                      50.6 |

<figure>
<img src="docs/numerov/media/media/image2.png" style="width:4.2in;height:2.66in" alt="Exercise 3. Relative error of E_{10} versus points per wavelength; the formula (kh)^4/240 (dashed) coincides with the computation." />
<figcaption><p>Exercise 3. Relative error of <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>E</mi><mn>10</mn></msub><annotation encoding="application/x-tex">E_{10}</annotation></semantics></math> versus points per wavelength; the formula <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mo stretchy="false" form="prefix">(</mo><mi>k</mi><mi>h</mi><msup><mo stretchy="false" form="postfix">)</mo><mn>4</mn></msup><mi>/</mi><mn>240</mn></mrow><annotation encoding="application/x-tex">(kh)^{4}/240</annotation></semantics></math> (dashed) coincides with the computation.</p></figcaption>
</figure>

**Comparison with the rule of thumb.** The rule “20–30 points per wavelength” of Part I gives relative errors of $`(2\pi/20)^{4}/240 = 4.1 \times 10^{- 5}`$ to $`(2\pi/30)^{4}/240 = 8.0 \times 10^{- 6}`$: it is adequate for 4–5 significant digits. For $`10^{- 6}`$ one needs about **51 points per wavelength**; in general $`P \approx 2\pi\,(240\,\varepsilon)^{- 1/4}`$ for a target relative error $`\varepsilon`$ — doubling the accuracy demand costs only a factor $`2^{1/4} = 1.19`$ in grid points, the benefit of a fourth-order method.
