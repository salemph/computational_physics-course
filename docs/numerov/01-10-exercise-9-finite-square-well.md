# Exercise 9 — Finite square well

**Question.** Turn Problem 2 into a bound-state problem with $`V = - V_{0}`$ for $`|x| < a/2`$, using the shooting/matching method of Problem 3 and the discontinuity correction of Problem 2; verify the even-state condition $`q\tan(qa/2) = \kappa`$.

**Analytical scheme.** With $`E < 0`$, $`q = \sqrt{2\left( V_{0} - |E| \right)}`$ inside and $`\kappa = \sqrt{2|E|}`$ outside, matching $`\psi'/\psi`$ at $`x = a/2`$ gives

$$
\text{even: }q\tan\frac{qa}{2} = \kappa,\quad\quad\text{odd: } - q\cot\frac{qa}{2} = \kappa.
$$

With $`V_{0} = 10`$, $`a = 2`$: $`\sqrt{2V_{0}}\, a/2 = 4.47`$, so there are $`\lceil 4.47/(\pi/2)\rceil = 3`$ bound states (even, odd, even). They were found with a root finder (`brentq`) to $`10^{- 15}`$.

**Numerical scheme.**

- Grid $`\lbrack - 8,8\rbrack`$; the well edges $`x = \pm 1`$ are grid nodes with $`V = - V_{0}/2`$.
- Outward Numerov from $`- 8`$ and inward from $`+ 8`$, matched at the **centre** $`x = 0`$ with the discrete Wronskian $`D(E)`$ of Problem 3. (The centre is inside the allowed region, and both integrations start in forbidden regions — the stable direction.)
- The edge correction of Problem 2 is applied in both directions: one-sided $`V`$ in stencils neighbouring an edge, and at an edge node the term $`\delta = - \frac{h^{3}}{12}\left\lbrack k^{2} \right\rbrack\psi'`$, with $`\psi'`$ from the side already integrated: $`\left( 3\psi_{e} - 4\psi_{e - 1} + \psi_{e - 2} \right)/2h`$ outward, $`\left( - 3\psi_{e} + 4\psi_{e + 1} - \psi_{e + 2} \right)/2h`$ inward.
- Odd states have $`\psi(0) = 0`$, so the two pieces are glued with the ratio at node $`m + 1`$ instead of $`m`$.

**Results** ($`h = 0.01`$, corrected):

| **state** | **E exact** | **E Numerov** | **\|ΔE\|** | **exact condition: lhs = κ** | **parity error** |
|----|---:|---:|---:|----|---:|
| even (n=0) | −9.180259926233 | −9.180259901486 | 2.5e-08 | 4.2849177183 = 4.2849177183 | 2.5e-14 |
| odd (n=1) | −6.779060021410 | −6.779059962042 | 5.9e-08 | 3.6821352559 = 3.6821352559 | 6.4e-10 |
| even (n=2) | −3.054233508774 | −3.054233501211 | 7.6e-09 | 2.4715313103 = 2.4715313103 | 1.2e-13 |

The exact energies satisfy the transcendental conditions to all printed digits; inserting the *numerical* energies leaves residuals of $`3.7 \times 10^{- 7}`$, $`2.3 \times 10^{- 7}`$ and $`1.5 \times 10^{- 8}`$ — consistent with $`|\Delta E|`$. The numerical wavefunctions have the correct parity ($`\psi( - x) = \pm \psi(x)`$).

**Convergence** (largest $`|\Delta E|`$ among the three states):

|     **h** | **misaligned** | **aligned** $`V_{0}/2`$ | **corrected** |
|----------:|---------------:|------------------------:|--------------:|
|       0.1 |       2.09e-02 |                3.64e-02 |      4.51e-04 |
|      0.05 |       5.12e-03 |                9.66e-03 |      3.28e-05 |
|     0.025 |       1.28e-03 |                2.48e-03 |      2.21e-06 |
|    0.0125 |       3.18e-04 |                6.28e-04 |      1.44e-07 |
|   0.00625 |       7.96e-05 |                1.58e-04 |      9.15e-09 |
|  0.003125 |       1.99e-05 |                3.97e-05 |      6.80e-10 |
| **order** |       **2.01** |                **1.96** |      **3.90** |

<figure>
<img src="docs/numerov/media/media/image7.png" style="width:5.83333in;height:2.21667in" alt="Exercise 9. (a) The three bound states of the finite well (even–odd–even); note the exponential tails in the classically forbidden regions. (b) Only the corrected treatment of the discontinuities converges with fourth order." />
<figcaption aria-hidden="true"><p>Exercise 9. (a) The three bound states of the finite well (even–odd–even); note the exponential tails in the classically forbidden regions. (b) Only the corrected treatment of the discontinuities converges with fourth order.</p></figcaption>
</figure>

**Answer.** The method works and the exact even/odd conditions are verified. The behaviour seen for the barrier repeats exactly for the well: without the correction the energies converge only as $`h^{2}`$, with the correction as $`h^{4}`$ (at $`h = 0.003`$ the corrected scheme is 30 000–60 000 times more accurate).
