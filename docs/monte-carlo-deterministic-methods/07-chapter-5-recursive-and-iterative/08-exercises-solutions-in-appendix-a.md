# 5.8 (h) Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**5.1** Using Eq. (5.3), compute ${DR}_{W}$ for $a = 100$ cm with $k_{0} = 2.24307$, $k_{1} = 0.976\, k_{0}$ and $k_{e} = k_{0} + 0.05$. How many iterations should a factor $10^{- 10}$ take? Compare with Table 5.1.

**5.2** Show that one GMRES iteration minimises the residual over $span\{ r_{0}\}$ and that GMRES never needs more iterations than the number of distinct eigenvalues of $I - K$ (in exact arithmetic).

**5.3** For an AR(1) process $X_{n + 1} = \lambda X_{n} + \epsilon_{n}$, show that $\tau_{int} = \frac{1}{2}\frac{1 + \lambda}{1 - \lambda}$, and relate this to the blocking plateau.

**5.4** Explain why DSA needs only 10 iterations for every $c$ in Table 5.2, using Eq. (2.10).
