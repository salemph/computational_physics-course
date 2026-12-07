# Chapter 6 — Convergence Theory for Both Families

> **In simple words.** “Converged” means three different things. A *discretised* answer converges when making the mesh finer stops changing it — but only if the scheme is **stable**. An *iteration* converges when the remaining error is small — not merely the last step. A *Monte Carlo* answer converges when the error bar is honest — which we can test by repeating the calculation many times and checking that the true value falls inside the bar about 68% of the time.

Chapters 1–5 measured convergence orders case by case. This chapter states the theory behind them in one place — what “converges” means for a discretisation, an iteration and a statistical estimate — and tests the two assumptions that are most often violated in practice: *stability* of a discretisation and *validity of the error bar* of a Monte Carlo tally.

```{toctree}
:maxdepth: 1
:titlesonly:

01-theory-and-illustration
02-analytical-schemes
03-numerical-schemes
04-results-and-verification
05-summary-of-observed-orders-in-these
06-known-faults-and-pitfalls-with
07-exercises-solutions-in-appendix-a
```

## References for Chapter 6

\[2\] Kalos & Whitlock (2008), Secs. 2.6–2.8. \[4\] Lux & Koblinger (1991), Ch. 7. \[22\] Roache (1994). \[23\] Lax & Richtmyer (1956). \[18\] MCNP6.2 manual (tally statistical checks).
