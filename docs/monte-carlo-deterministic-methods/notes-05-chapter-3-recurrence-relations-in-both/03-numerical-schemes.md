# 3.3 (c) Numerical schemes

1.  **Legendre check:** forward recurrence to $L$, partial generating-function sum, comparison with $\left( 1 - 2\mu t + t^{2} \right)^{- 1/2}$.
2.  $E_{n}$**:** $E_{1}$ by its power series ($x \leq 1$) or a continued fraction evaluated with the modified Lentz algorithm ($x > 1$); forward recurrence to $E_{30}$; backward recurrence from a value perturbed by $10^{- 10}$.
3.  **Skip-ahead:** square-and-multiply with the 24-bit-split modular product of Chapter 1, checked against $k$ single steps.
4.  **Neumann series:** Monte Carlo (beam on a slab, collision counter per history) and the collision-probability recurrence (3.1) with 200 flat-source regions and the escape probability $P_{i \rightarrow R} = \left\lbrack E_{3}\left( t_{i} \right) - E_{3}\left( t_{i} + \tau \right) \right\rbrack/(2\tau)$.
