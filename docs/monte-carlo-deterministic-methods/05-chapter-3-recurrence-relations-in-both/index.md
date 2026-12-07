# Chapter 3 — Recurrence Relations in Both Methods

> **In simple words.** A *recurrence* is a rule that builds the next number from the previous ones: the next random number from the last one, the flux in the next cell from the flux in this cell, the next Legendre polynomial from the two before it, the next collision from the last collision. Both families of methods are full of them. A recurrence can be *stable* (small errors stay small) or *unstable* (small errors explode) — and the direction in which you run it decides which.

Almost every algorithm in these notes is, at its core, a **recurrence**: a rule that produces the next number from the previous ones. Monte Carlo is built on the recurrence of the random-number generator and on the Neumann series of collisions; deterministic methods sweep cell by cell, march in energy, and evaluate special functions by three-term recurrences. Whether a recurrence is *stable* decides whether the result is right. This chapter collects the recurrences of Chapters 1–2, adds the ones they relied on silently, and tests the stability of each.

```{toctree}
:maxdepth: 1
:titlesonly:

01-theory-and-illustration
02-analytical-schemes
03-numerical-schemes
04-codes-python-3-and-fortran-90
05-verification
06-normalisation-eigen-structure-error-and
07-known-faults-and-pitfalls-with
08-exercises-solutions-in-appendix-a
```

## References for Chapter 3

\[1\] Lewis & Miller (1984), Secs. 3-3, 5-3. \[2\] Kalos & Whitlock (2008), Ch. 9. \[9\] NIST DLMF §§8.19.12, 18.9.1, 18.9.13, 18.12.11. \[20\] Gautschi (1967).
