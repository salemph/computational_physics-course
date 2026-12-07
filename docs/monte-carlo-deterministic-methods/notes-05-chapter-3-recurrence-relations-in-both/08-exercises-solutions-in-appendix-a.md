# 3.8 (h) Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**3.1** Show that $( - x)^{n}/n!$ solves the homogeneous part of the $E_{n}$ recurrence and use it to explain why forward recurrence is stable for $n > x$.

**3.2** Prove that the cost of skip-ahead by $k$ is at most $2\lceil\log_{2}k\rceil$ modular multiplications. How many are needed for $k = 10^{12}$?

**3.3** Using Eq. (3.3), estimate how many collision orders must be summed to obtain the $T = 2$, $c = 0.9$ transmission to $10^{- 6}$.

**3.4** For an infinite medium, show that the Neumann series of the scalar flux from a unit isotropic source is $\phi = \sum c^{n}/\Sigma_{t} = 1/\Sigma_{a}$.

**3.5** Derive the Sturm-sequence recurrence $q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}$ from Gaussian elimination of $\mathbf{H} - \lambda\mathbf{I}$ and explain why the number of negative $q_{i}$ equals the number of eigenvalues below $\lambda$.
