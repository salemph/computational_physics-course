# 3.7 (g) Known faults and pitfalls — with demonstrations

**Pitfall 1 — recurring in the wrong direction.** Demonstrated above: backward recurrence for $E_{n}(0.5)$ loses all 16 digits and the result is wrong by 28 orders of magnitude, with no warning. The same happens to forward recurrence for Bessel functions $J_{n}(x)$ with $n > x$ (use Miller’s backward algorithm) \[20\].

**Pitfall 2 — overlapping random-number streams.** Running replicas with seeds 1, 2, 3, … of a multiplicative generator does *not* give independent streams; and seeds that differ only by being made odd collapse to the *same* stream — in our resonance study, seeds 1002 and 1003 produced identical results because the generator forces an even seed to the next odd number. Use skip-ahead strides (Chapter 6 uses $10^{9}$ numbers per replica).

**Pitfall 3 — a truncated series that looks converged.** Truncating the Neumann series after 10 collisions gives $\sum T_{n} = 0.3484$, 2.3% below the true 0.3565, although each term is accurate to six digits. Estimate the tail with Eq. (3.3).

**Pitfall 4 — the recurrence is right, the input is wrong.** While writing the Fortran code for Chapter 6, a reference value `4.539992976248485e-05` was passed on the command line into a 16-character buffer; Fortran silently truncated it to `4.53999297624848`, i.e. 4.54, and every confidence interval “failed”. Declare string buffers long enough and echo inputs.

**Key points to remember.** (1) Every algorithm in these notes is built on recurrences: random numbers, sweeps, special functions, collisions, energy marching. (2) Run a recurrence in the direction in which errors shrink; the wrong direction can destroy all digits. (3) Skip-ahead jumps the random-number recurrence by $10^{12}$ steps in 54 multiplications — independent streams for parallel runs. (4) The Neumann series of collisions is the same mathematics in both families: Monte Carlo samples it term by term, deterministic methods sum it by matrix recurrence; its convergence ratio is an eigenvalue.
