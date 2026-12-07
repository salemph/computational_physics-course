# 2.8 (h) Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**2.1** Derive the $P_{1}$ equations from (2.3) and show that the Marshak boundary condition $\phi/2 + D\phi\prime = 0$ at the right face corresponds to zero incoming partial current, $J^{-} = \phi/4 - J/2 = 0$.

**2.2** Show from the generating function (2.1) that $P_{l}(1) = 1$ and $P_{l}( - \mu) = ( - 1)^{l}P_{l}(\mu)$, and derive the recurrence (2.2).

**2.3** Prove that an $N$-point Gauss rule integrates polynomials of degree $2N - 1$ exactly. Why does a double-Gauss rule of the same total order integrate $\int_{0}^{1}\mu\psi\, d\mu$ exactly when $\psi$ is a polynomial on each half-range?

**2.4** Derive the diamond-difference transmission factor $(1 - \tau/2\mu)/(1 + \tau/2\mu)$ and show that it is the (1,1) Padé approximant of $e^{- \tau/\mu}$. What is the step-characteristic factor?

**2.5** Derive Eq. (2.9) for source iteration. Then derive Eq. (2.10) for DSA and find $\lambda$ at which $\left| \omega_{DSA} \right|$ is largest.

**2.6** Solve Eq. (2.12) for $c = 0.8$ and compare $1/\nu_{0}$ with the diffusion value. Explain why the two agree as $c \rightarrow 1$.

**2.7** For the one-group Ua slab, find the critical half-thickness predicted by diffusion theory with (a) the Marshak condition and (b) the extrapolation distance $0.7104\lambda_{tr}$. Compare with the exact 2.872934 cm.

**2.8** Write the one-dimensional spherical $S_{N}$ equation including the angular-redistribution term $\frac{1 - \mu^{2}}{r}\partial_{\mu}\psi$, and outline how the weighted-diamond scheme in angle starts the sweep at $\mu = - 1$.
