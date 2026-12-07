# Chapter 5 — Recursive and Iterative Algorithms: Power, Wielandt, Krylov and Markov Chains

> **In simple words.** Most calculations are *repeated until nothing changes*: recompute the fission source until it settles, re-sweep the flux until it settles, take Metropolis steps until the averages settle. How fast “settling” happens is set by one number — the ratio of the second-largest to the largest eigenvalue. When that ratio is close to 1, plain iteration crawls; the art is to change the iteration so that the ratio becomes small (Wielandt shift, DSA, GMRES), or, in Monte Carlo, to choose steps so that successive samples forget each other quickly.

Both families reach their answers by iterating a map until it stops changing: the power iteration of a $k$-calculation (deterministic and Monte Carlo), the source iteration of the within-group problem, and the Markov chain of Metropolis sampling. This chapter treats each as a recursion $x^{(n + 1)} = \mathcal{M}\left( x^{(n)} \right)$, derives its convergence rate from the eigenvalues of $\mathcal{M}$, and shows how to accelerate it.

```{toctree}
:maxdepth: 1
:titlesonly:

01-theory-and-illustration
02-analytical-schemes
03-numerical-schemes
04-codes-python-3-and-fortran-90
05-verification
06-error-eigen-structure-and-convergence
07-known-faults-and-pitfalls-with
08-exercises-solutions-in-appendix-a
```

## References for Chapter 5

\[1\] Lewis & Miller (1984), Secs. 2-4, 3-5. \[2\] Kalos & Whitlock (2008), Sec. 3.7. \[8\] Adams & Larsen (2002). \[21\] Saad & Schultz (1986). \[24\] Sokal (1997).
