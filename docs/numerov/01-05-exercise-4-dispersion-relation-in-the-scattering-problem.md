# Exercise 4 — Dispersion relation in the scattering problem

**Question.** Replace $`e^{ikx}`$ by $`e^{ik_{h}x}`$ in the starting values and in the extraction of $`A,B`$ (Problem 2). Does the error decrease? Why?

**Prediction.** In the free regions $`V = 0`$ the *discrete* solutions of the Numerov recursion are exactly $`e^{\pm ik_{h}x}`$. With $`e^{ik_{h}x}`$ the right boundary is an exact transmitted discrete wave and the decomposition on the left is exact, so the free regions contribute *no* error and the result should not depend on the padding length. With $`e^{ikx}`$ the two starting values contain a tiny admixture of the reflected discrete wave, of relative size $`\sim \left( k_{h} - k \right)/k \sim (kh)^{4}/480`$. Two arguments suggest that the gain will be small: (i) $`T = 1/|A|^{2}`$ depends only on moduli, so the accumulated phase error $`k^{5}h^{4}X/480`$ cancels; (ii) the $`(kh)^{4}/480`$ coefficient is small compared with the error committed inside the barrier.

**Method.** `scatter(..., use_kh=True)` computes $`k_{h} = arccos\left\lbrack \left( 1 - \frac{5}{12}(kh)^{2} \right)/\left( 1 + \frac{1}{12}(kh)^{2} \right) \right\rbrack/h`$ and uses it in both the start and the $`2 \times 2`$ extraction. The corrected discontinuity treatment of Problem 2 is used in all runs.

**Results** ($`V_{0} = 5`$, $`a = 1`$):

| **h** | **E=2, pad 2:** $`e^{ikx}`$ | **E=2, pad 2:** $`e^{ik_{h}x}`$ | **E=8, pad 2:** $`e^{ikx}`$ | **E=8, pad 2:** $`e^{ik_{h}x}`$ | **E=8, pad 20:** $`e^{ikx}`$ | **E=8, pad 20:** $`e^{ik_{h}x}`$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 8.41e-06 | 8.59e-06 | 3.12e-04 | 2.89e-04 | 3.19e-04 | 2.89e-04 |
| 0.05 | 5.40e-07 | 5.52e-07 | 2.10e-05 | 1.98e-05 | 2.16e-05 | 1.98e-05 |
| 0.025 | 3.43e-08 | 3.50e-08 | 1.34e-06 | 1.28e-06 | 1.38e-06 | 1.28e-06 |
| 0.0125 | 2.16e-09 | 2.20e-09 | 8.45e-08 | 8.09e-08 | 8.71e-08 | 8.09e-08 |
| 0.00625 | 1.36e-10 | 1.39e-10 | 5.29e-09 | 5.08e-09 | 5.46e-09 | 5.08e-09 |

<figure>
<img src="docs/numerov/media/media/image3.png" style="width:5.83333in;height:2.21667in" alt="Exercise 4. The four curves for each energy practically coincide: replacing k by k_h does not change the convergence." />
<figcaption><p>Exercise 4. The four curves for each energy practically coincide: replacing <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mi>k</mi><annotation encoding="application/x-tex">k</annotation></semantics></math> by <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>k</mi><mi>h</mi></msub><annotation encoding="application/x-tex">k_{h}</annotation></semantics></math> does not change the convergence.</p></figcaption>
</figure>

**Answer.** The error changes by only −8 % to +2 %, and the order remains 4. With $`e^{ik_{h}x}`$ the result becomes **exactly independent of the padding length** (identical digits for padding 2 and 20), which confirms that the free regions are now treated exactly; with $`e^{ikx}`$ a 2–10 % padding dependence remains. The error does not decrease substantially because:

1.  $`T`$ **is phase-insensitive.** The dominant consequence of $`k \neq k_{h}`$ is a phase error, which cancels in $`|A|^{2}`$ and $`|B|^{2}`$.
2.  **The error lives in the barrier.** The remaining $`O\left( h^{4} \right)`$ error comes from integrating through the region $`0 < x < a`$, where $`\psi`$ changes rapidly (evanescent or short-wavelength) and from the edge treatment — the boundary treatment cannot remove it.

The modification is still good practice: it makes the result independent of where the computational box ends.
