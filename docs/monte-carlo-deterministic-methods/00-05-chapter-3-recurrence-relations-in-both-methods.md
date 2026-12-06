# Chapter 3 — Recurrence Relations in Both Methods

> **In simple words.** A *recurrence* is a rule that builds the next number from the previous ones: the next random number from the last one, the flux in the next cell from the flux in this cell, the next Legendre polynomial from the two before it, the next collision from the last collision. Both families of methods are full of them. A recurrence can be *stable* (small errors stay small) or *unstable* (small errors explode) — and the direction in which you run it decides which.

Almost every algorithm in these notes is, at its core, a **recurrence**: a rule that produces the next number from the previous ones. Monte Carlo is built on the recurrence of the random-number generator and on the Neumann series of collisions; deterministic methods sweep cell by cell, march in energy, and evaluate special functions by three-term recurrences. Whether a recurrence is *stable* decides whether the result is right. This chapter collects the recurrences of Chapters 1–2, adds the ones they relied on silently, and tests the stability of each.

## 3.1 (a) Theory and illustration

**Linear recurrences and their solutions.** A first-order linear recurrence $`y_{n + 1} = a_{n}y_{n} + b_{n}`$ propagates an error $`\varepsilon_{n}`$ as $`\varepsilon_{n + 1} = a_{n}\varepsilon_{n}`$; it is stable if $`\prod\left| a_{n} \right|`$ stays bounded. A three-term recurrence $`y_{n + 1} + a_{n}y_{n} + b_{n}y_{n - 1} = 0`$ has two independent solutions. If one of them, $`f_{n}`$, satisfies $`f_{n}/g_{n} \rightarrow 0`$ for every other solution $`g_{n}`$, then $`f_{n}`$ is the **minimal** solution and $`g_{n}`$ **dominant**. Computing a minimal solution in the forward direction is unstable: any rounding error excites the dominant solution, which then swamps it. The cure is to recur in the direction in which the wanted solution dominates — Miller’s backward algorithm or a continued fraction \[20\].

**The recurrences used in these notes.**

| **Where** | **Recurrence** | **Family** | **Stable direction** |
|----|----|----|----|
| Random numbers (Ch. 1) | 
$$
x_{n + 1} = g\, x_{n}\ mod\ 2^{48}
$$ | MC | exact integer arithmetic; skip-ahead $`x_{n + k} = g^{k}x_{n}`$ |
| Collision series (Ch. 1, 3) | collision density $`f_{n + 1} = c\, P^{T}f_{n}`$ (Neumann series) | MC & det. | converges if $`\rho\left( cP^{T} \right) < 1`$ |
| Power iteration (Chs. 1, 2, 5) | 
$$
S^{(g + 1)} = \frac{1}{k}FL^{- 1}S^{(g)}
$$ | MC & det. | converges at rate DR |
| Diamond-difference sweep (Ch. 2) | 
$$
\psi_{i + 1/2} = \frac{1 - \tau/2\mu}{1 + \tau/2\mu}\psi_{i - 1/2} + \ldots
$$ | det. | always bounded; oscillates if $`\tau > 2\mu`$ |
| Legendre polynomials (Ch. 2) | $`(l + 1)P_{l + 1} = (2l + 1)\mu P_{l} - lP_{l - 1}`$ (DLMF 18.9.1) | det. | forward, for $`\mu \in \lbrack - 1,1\rbrack`$ |
| Laguerre polynomials (hydrogen) | DLMF 18.9.13 | det. | forward |
| Exponential integrals (CP, Ch. 2) | $`E_{n + 1}(x) = \frac{1}{n}\left\lbrack e^{- x} - xE_{n}(x) \right\rbrack`$ (DLMF 8.19.12) | det. | forward; backward unstable for $`n > x`$ |
| Thomas algorithm, Sturm sequence (Ch. 2) | $`c'_{i} = c_{i}/\left( b_{i} - a_{i}c'_{i - 1} \right)`$; $`q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}`$ | det. | stable for diagonally dominant / symmetric matrices |
| Numerov (App. B) | three-term recurrence for $`u_{i + 1}`$ | det. | outward for growing, inward for decaying solutions |
| Slowing down in energy (Ch. 4) | $`F_{i}`$ from $`F_{k < i}`$ | det. | marching downward in energy |

**The Neumann series: the recurrence that connects the two families.** Write the emission density after the $`n`$-th collision as $`e_{n}`$. Between collisions, neutrons stream and collide; with the collision-probability matrix $`P`$ of Chapter 2 \[1, Sec. 5-3\],

$$
f_{n + 1} = c\, P^{T}f_{n},\quad\quad T_{n} = \sum_{i}^{}c\, f_{n,i}\, P_{i \rightarrow R},\quad\quad\phi = \sum_{n = 0}^{\infty}\phi_{n}.\quad\quad(3.1)
$$python

Monte Carlo samples the terms of this series one history at a time — a neutron that has made $`n`$ collisions contributes to term $`n`$ — while the deterministic method sums the same terms by matrix–vector recurrence. Counting the collisions of each transmitted Monte Carlo neutron gives the individual terms $`T_{n}`$ and allows a term-by-term comparison of the two families (Section 3.5).

## 3.2 (b) Analytical schemes

**Skip-ahead for the generator.** Because $`x_{n} = g^{n}x_{0}\ mod\ 2^{48}`$, the state $`k`$ steps ahead is

$$
x_{n + k} = \left( g^{k}\ mod\ 2^{48} \right)\, x_{n}\ mod\ 2^{48},\quad\quad g^{k}\ \text{by repeated squaring:}\ g^{k} = \prod_{j:\, k_{j} = 1}^{}g^{2^{j}},\quad\quad(3.2)
$$python

which costs $`O\left( \log_{2}k \right)`$ multiplications. It gives every replica, batch or parallel process its own non-overlapping stream — the basis of reproducible parallel Monte Carlo.

**Stability of the** $`E_{n}`$ **recurrence.** From $`E_{n + 1} = \left( e^{- x} - xE_{n} \right)/n`$, a perturbation $`\varepsilon_{n}`$ propagates forward as $`\varepsilon_{n + 1} = - \frac{x}{n}\varepsilon_{n}`$ and backward ($`E_{n} = \left( e^{- x} - nE_{n + 1} \right)/x`$) as $`\varepsilon_{n} = - \frac{n}{x}\varepsilon_{n + 1}`$. Forward, errors are damped whenever $`n > x`$; backward, they are amplified by $`\prod n/x`$, which for $`x = 0.5`$ and $`n`$ from 30 down to 1 is $`30!/{0.5}^{29} \approx 1.4 \times 10^{41}`$ in the worst case. The rule — recur in the direction in which the error multiplier is below one — is the content of Gautschi’s theory of minimal solutions \[20\].

**Legendre series and the generating function.** The partial sums $`\sum_{l \leq L}^{}P_{l}(\mu)t^{l}`$ converge to $`\left( 1 - 2\mu t + t^{2} \right)^{- 1/2}`$ geometrically, like $`t^{L}`$ (for $`|\mu| < 1`$); comparing them with the closed form (2.1) is an independent check of the recurrence that does not need any tabulated value.

**Neumann recurrence and its eigenvalue.** By the Perron–Frobenius theorem the non-negative matrix $`cP^{T}`$ has a dominant eigenvalue $`\rho`$ with a positive eigenvector. For large $`n`$, $`f_{n} \propto \rho^{n}`$ and therefore

$$
\frac{T_{n + 1}}{T_{n}}\  \rightarrow \ \rho\left( cP^{T} \right),\quad\quad\sum_{n > N}^{}T_{n} \approx T_{N}\frac{\rho}{1 - \rho}.\quad\quad(3.3)
$$python

The ratio of successive collision orders is an *eigenvalue* of the recurrence, and $`\rho < 1`$ is the condition for the series — and for source iteration, which sums it — to converge (compare $`\rho_{SI} = c`$ in an infinite medium, Eq. 2.9).

## 3.3 (c) Numerical schemes

1.  **Legendre check:** forward recurrence to $`L`$, partial generating-function sum, comparison with $`\left( 1 - 2\mu t + t^{2} \right)^{- 1/2}`$.
2.  $`E_{n}`$**:** $`E_{1}`$ by its power series ($`x \leq 1`$) or a continued fraction evaluated with the modified Lentz algorithm ($`x > 1`$); forward recurrence to $`E_{30}`$; backward recurrence from a value perturbed by $`10^{- 10}`$.
3.  **Skip-ahead:** square-and-multiply with the 24-bit-split modular product of Chapter 1, checked against $`k`$ single steps.
4.  **Neumann series:** Monte Carlo (beam on a slab, collision counter per history) and the collision-probability recurrence (3.1) with 200 flat-source regions and the escape probability $`P_{i \rightarrow R} = \left\lbrack E_{3}\left( t_{i} \right) - E_{3}\left( t_{i} + \tau \right) \right\rbrack/(2\tau)`$.

## 3.4 (d) Codes — Python 3 and Fortran 90

`rec_demo.py` and `rec_demo.f90` (Appendix C) implement the four modes `legendre`, `expint`, `skip`, `neumann`. The Fortran version shares `rng_mod.f90` with Chapter 1. The skip-ahead kernel:

    function skip_ahead(x0, kin) result(xk)        ! x_{n+k} = g^k x_n mod 2^48
      integer(i8), intent(in) :: x0, kin
      integer(i8) :: xk, gk, base, kq
      gk = 1_i8 ; base = G ; kq = kin
      do while (kq > 0)
         if (mod(kq, 2_i8) == 1) gk = mulmod48(gk, base)
         base = mulmod48(base, base) ; kq = kq/2
      end do
      xk = mulmod48(gk, x0)
    end function skip_ahead

**Cross-check.** For every mode the two languages print identical digits: e.g. the 200 000-history Neumann table, the $`E_{n}`$ tables, and the skip-ahead result $`x_{1000} = 78\, 021\, 279\, 959\, 517`$ and $`x_{10^{12}} = 28\, 772\, 838\, 068\, 541`$.

## 3.5 (e) Verification

**Legendre recurrence against its generating function** ($`\mu = 0.7`$, $`t = 0.5`$):

| 
$$
L
$$ | **5** | **10** | **20** | **40** | **60** |
|----|----|----|----|----|----|
| 
$$
|\sum_{l \leq L}^{}P_{l}t^{l} - \left( 1 - 2\mu t + t^{2} \right)^{- 1/2}|
$$ | 
$$
8.8 \times 10^{- 4}
$$ | 
$$
1.5 \times 10^{- 4}
$$ | 
$$
6.0 \times 10^{- 8}
$$ | 
$$
2.4 \times 10^{- 14}
$$ | 0 |

**Exponential integrals.** The forward values agree with SciPy’s `expn` to 15–16 significant figures for $`x = 0.5`$, 5 and 20 and all $`n \leq 30`$.

**Skip-ahead.** $`10^{6}`$ single steps take 0.30 s in Python; the jump takes $`2 \times 10^{- 5}`$ s and gives the identical state.

**Neumann series — Monte Carlo against the collision-probability recurrence** ($`T = 2`$ mfp, $`c = 0.9`$, $`10^{6}`$ histories, 200 regions):

| 
$$
n
$$ | **0** | **1** | **2** | **3** | **4** | **5** | **8** | **10** |
|----|----|----|----|----|----|----|----|----|
| MC $`T_{n}`$ | 0.13477(34) | 0.05546(23) | 0.04400(21) | 0.03364(18) | 0.02480(16) | 0.01822(13) | 0.006732(82) | 0.003346(58) |
| CP recurrence | 0.135335 | 0.055362 | 0.043786 | 0.033470 | 0.024916 | 0.018209 | 0.006697 | 0.003362 |

The two families agree term by term. ($`T_{0} = e^{- 2}`$ exactly in the deterministic column.) The sum of the CP terms through $`n = 40`$ is 0.356504, against the $`S_{256}`$ transmission 0.356501 of Chapter 6 — the Neumann series and the discrete-ordinates solution are the same answer.

<figure>
<img src="docs/monte-carlo-deterministic-methods/media/media/image23.png" style="width:5.54167in;height:2.73463in" alt="Left: transmission by collision order, Monte Carlo against the deterministic recurrence; right: partial sums converging to the total transmission." />
<figcaption aria-hidden="true"><p>Left: transmission by collision order, Monte Carlo against the deterministic recurrence; right: partial sums converging to the total transmission.</p></figcaption>
</figure>

## 3.6 (f) Normalisation, eigen-structure, error and convergence

**The eigenvalue of the Neumann recurrence.** The ratio $`T_{n + 1}/T_{n}`$ at $`n = 39`$ is 0.704717, equal to the dominant eigenvalue of $`cP^{T}`$, $`\rho = 0.704717`$, computed independently by a dense eigen-solver. The series therefore converges geometrically with ratio 0.70; the tail after 40 collisions is $`\approx T_{40}\rho/(1 - \rho) \approx 2 \times 10^{- 7}`$. In an infinite medium $`\rho = c`$; leakage lowers it — the same spectral radius that governs source iteration.

**Error propagation in recurrences.** The figure below shows the relative error of $`E_{n}(x)`$ computed forward (solid) and backward from a value perturbed by $`10^{- 10}`$ (dashed). Forward is accurate to $`10^{- 16}`$ at all three arguments. Backward at $`x = 0.5`$ amplifies the $`10^{- 10}`$ start error to $`10^{28}`$ at $`n = 1`$; at $`x = 20`$ it is harmless ($`< 10^{- 9}`$), exactly as the multiplier $`n/x`$ predicts.

<figure>
<img src="docs/monte-carlo-deterministic-methods/media/media/image24.png" style="width:3.85in;height:2.39384in" alt="Stability of the E_n recurrence: the direction of recursion decides the error." />
<figcaption><p>Stability of the <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>E</mi><mi>n</mi></msub><annotation encoding="application/x-tex">E_{n}</annotation></semantics></math> recurrence: the direction of recursion decides the error.</p></figcaption>
</figure>

**Normalisation.** In the Neumann comparison both columns are per incident neutron; the Monte Carlo tally of order $`n`$ is a Bernoulli score with variance $`T_{n}\left( 1 - T_{n} \right)/N`$, the error bars in the table.

## 3.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — recurring in the wrong direction.** Demonstrated above: backward recurrence for $`E_{n}(0.5)`$ loses all 16 digits and the result is wrong by 28 orders of magnitude, with no warning. The same happens to forward recurrence for Bessel functions $`J_{n}(x)`$ with $`n > x`$ (use Miller’s backward algorithm) \[20\].

**Pitfall 2 — overlapping random-number streams.** Running replicas with seeds 1, 2, 3, … of a multiplicative generator does *not* give independent streams; and seeds that differ only by being made odd collapse to the *same* stream — in our resonance study, seeds 1002 and 1003 produced identical results because the generator forces an even seed to the next odd number. Use skip-ahead strides (Chapter 6 uses $`10^{9}`$ numbers per replica).

**Pitfall 3 — a truncated series that looks converged.** Truncating the Neumann series after 10 collisions gives $`\sum T_{n} = 0.3484`$, 2.3% below the true 0.3565, although each term is accurate to six digits. Estimate the tail with Eq. (3.3).

**Pitfall 4 — the recurrence is right, the input is wrong.** While writing the Fortran code for Chapter 6, a reference value `4.539992976248485e-05` was passed on the command line into a 16-character buffer; Fortran silently truncated it to `4.53999297624848`, i.e. 4.54, and every confidence interval “failed”. Declare string buffers long enough and echo inputs.

**Key points to remember.** (1) Every algorithm in these notes is built on recurrences: random numbers, sweeps, special functions, collisions, energy marching. (2) Run a recurrence in the direction in which errors shrink; the wrong direction can destroy all digits. (3) Skip-ahead jumps the random-number recurrence by $`10^{12}`$ steps in 54 multiplications — independent streams for parallel runs. (4) The Neumann series of collisions is the same mathematics in both families: Monte Carlo samples it term by term, deterministic methods sum it by matrix recurrence; its convergence ratio is an eigenvalue.

## 3.8 (h) Exercises (solutions in Appendix A)

**3.1** Show that $`( - x)^{n}/n!`$ solves the homogeneous part of the $`E_{n}`$ recurrence and use it to explain why forward recurrence is stable for $`n > x`$.

**3.2** Prove that the cost of skip-ahead by $`k`$ is at most $`2\lceil\log_{2}k\rceil`$ modular multiplications. How many are needed for $`k = 10^{12}`$?

**3.3** Using Eq. (3.3), estimate how many collision orders must be summed to obtain the $`T = 2`$, $`c = 0.9`$ transmission to $`10^{- 6}`$.

**3.4** For an infinite medium, show that the Neumann series of the scalar flux from a unit isotropic source is $`\phi = \sum c^{n}/\Sigma_{t} = 1/\Sigma_{a}`$.

**3.5** Derive the Sturm-sequence recurrence $`q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}`$ from Gaussian elimination of $`\mathbf{H} - \lambda\mathbf{I}`$ and explain why the number of negative $`q_{i}`$ equals the number of eigenvalues below $`\lambda`$.

## References for Chapter 3

\[1\] Lewis & Miller (1984), Secs. 3-3, 5-3. \[2\] Kalos & Whitlock (2008), Ch. 9. \[9\] NIST DLMF §§8.19.12, 18.9.1, 18.9.13, 18.12.11. \[20\] Gautschi (1967).
