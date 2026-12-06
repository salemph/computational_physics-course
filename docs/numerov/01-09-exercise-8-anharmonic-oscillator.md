# Exercise 8 — Anharmonic oscillator

**Question.** Use the Problem 3 code for $`V = x^{2}/2 + \lambda x^{4}`$, $`\lambda = 0.1`$; check against first-order perturbation theory $`\Delta E_{n} = \frac{3\lambda}{4}\left( 2n^{2} + 2n + 1 \right)`$ for small $`\lambda`$.

**First-order perturbation theory.** With $`x = \left( a + a^{\dagger} \right)/\sqrt{2}`$, $`\langle n\left| x^{4} \right|n\rangle = \frac{3}{4}\left( 2n^{2} + 2n + 1 \right)`$, hence $`\Delta E_{n}^{(1)} = \frac{3\lambda}{4}\left( 2n^{2} + 2n + 1 \right)`$: coefficients 0.75, 3.75, 9.75 for $`n = 0,1,2`$. For the ground state the series continues $`E_{0} = \frac{1}{2} + \frac{3}{4}\lambda - \frac{21}{8}\lambda^{2} + \frac{333}{16}\lambda^{3} - \ldots`$ (an asymptotic, divergent series).

**Method.** The Problem 3 module is imported unchanged and only its potential is replaced (`P3.V = lambda x: 0.5*x*x + lam*x**4`); box $`\lbrack - 6,6\rbrack`$, $`h = 0.01`$. As an **independent check**, the Hamiltonian is also diagonalised in a basis of 160 harmonic-oscillator states (`ho_basis_energies`).

**Results.**

| **λ** | **n** | **E Numerov** | **E basis** | **(E − E⁽⁰⁾)/λ** | **1st-order coef.** |
|---:|---:|---:|---:|---:|---:|
| 1e-4 | 0 | 0.500074973732 | 0.500074973771 | 0.749737 | 0.75 |
| 1e-4 | 1 | 1.500374793721 | 1.500374793994 | 3.747937 | 3.75 |
| 1e-4 | 2 | 2.500974231527 | 2.500974232502 | 9.742315 | 9.75 |
| 1e-3 | 0 | 0.500747395535 | 0.500747395575 | 0.747396 | 0.75 |
| 1e-3 | 1 | 1.503729615426 | 1.503729615703 | 3.729615 | 3.75 |
| 1e-3 | 2 | 2.509674351733 | 2.509674352726 | 9.674352 | 9.75 |
| 1e-2 | 0 | 0.507256204483 | 0.507256204525 | 0.725620 | 0.75 |
| 1e-2 | 1 | 1.535648277992 | 1.535648278297 | 3.564828 | 3.75 |
| 1e-2 | 2 | 2.590845795041 | 2.590845796191 | 9.084580 | 9.75 |
| **0.1** | 0 | **0.559146327122** | 0.559146327184 | 0.591463 | 0.75 |
| **0.1** | 1 | **1.769502643379** | 1.769502643950 | 2.695026 | 3.75 |
| **0.1** | 2 | **3.138624305981** | 3.138624308498 | 6.386243 | 9.75 |

<figure>
<img src="docs/numerov/media/media/image6.png" style="width:4.2in;height:2.64193in" alt="Exercise 8. Energy shift divided by λ; the dotted lines are the first-order coefficients \frac34(2n^2+2n+1), the dashed line the second-order result \frac34-\frac{21}{8}\lambda for n=0." />
<figcaption><p>Exercise 8. Energy shift divided by λ; the dotted lines are the first-order coefficients <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mfrac><mn>3</mn><mn>4</mn></mfrac><mrow><mo stretchy="true" form="prefix">(</mo><mn>2</mn><msup><mi>n</mi><mn>2</mn></msup><mo>+</mo><mn>2</mn><mi>n</mi><mo>+</mo><mn>1</mn><mo stretchy="true" form="postfix">)</mo></mrow></mrow><annotation encoding="application/x-tex">\frac{3}{4}\left( 2n^{2} + 2n + 1 \right)</annotation></semantics></math>, the dashed line the second-order result <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mfrac><mn>3</mn><mn>4</mn></mfrac><mo>−</mo><mfrac><mn>21</mn><mn>8</mn></mfrac><mi>λ</mi></mrow><annotation encoding="application/x-tex">\frac{3}{4} - \frac{21}{8}\lambda</annotation></semantics></math> for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>n</mi><mo>=</mo><mn>0</mn></mrow><annotation encoding="application/x-tex">n = 0</annotation></semantics></math>.</p></figcaption>
</figure>

**Answer.**

- **Small λ.** $`\left( E_{n} - E_{n}^{(0)} \right)/\lambda`$ tends to 0.75, 3.75, 9.75 as $`\lambda \rightarrow 0`$ (at $`\lambda = 10^{- 4}`$: 0.7497, 3.7479, 9.7423). The deviation is linear in $`\lambda`$, as expected from the second-order term: for $`n = 0`$, $`\frac{3}{4} - \frac{21}{8}\left( 10^{- 3} \right) = 0.747375`$, and adding the third-order term $`\frac{333}{16}\left( 10^{- 3} \right)^{2}`$ gives 0.747396 — exactly the computed value.
- **λ = 0.1.** $`E_{0} = 0.5591463271`$, in agreement with the basis diagonalisation to $`6 \times 10^{- 11}`$ (the Numerov discretisation error at $`h = 0.01`$). First-order perturbation theory gives 0.575 (+2.8 %); for $`n = 2`$ it gives 3.475 instead of 3.1386 (+11 %), because the higher states extend to larger $`|x|`$ where $`\lambda x^{4}`$ is no longer small. Adding more terms does not help much (second order 0.54875, third order 0.56956): the perturbation series is asymptotic.
- **Practical remarks.** The Problem 3 code works unchanged because the turning-point estimate $`\sqrt{2E}`$ lies slightly outside the true turning point, which only places the matching node a little inside the forbidden region — harmless. A smaller box ($`L = 6`$) is sufficient because the quartic term makes the wavefunctions decay faster.
