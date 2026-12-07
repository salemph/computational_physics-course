# 1.8 (h) Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**1.1** Derive the sampling rule $r = R\xi^{1/3}$ for a uniform point in a sphere, and the rule for a point uniformly distributed on its surface.

**1.2** Show that the collision estimator $\sum\nu\Sigma_{f}/\Sigma_{t}$ and the absorption estimator (score $\nu\Sigma_{f}/\Sigma_{a}$ at each absorption) have the same expectation. Which has the smaller variance in a highly scattering medium?

**1.3** For the pure absorber, the analog transmission score is Bernoulli with $p = e^{- T}$. Derive the relative error after $N$ histories and the number of histories needed for 1% relative error at $T = 2$, 5, 10 mean free paths.

**1.4** Prove that survival biasing with Russian roulette is unbiased, and show why it does *not* change the FOM for a pure absorber.

**1.5** Show that for $\psi_{\alpha} = e^{- \alpha r}$, $E_{L} = - \alpha^{2}/2 + (\alpha - 1)/r$, and derive $E(\alpha)$ and $\operatorname{Var}\left( E_{L} \right) = (\alpha - 1)^{2}\langle r^{- 2}\rangle - \left\lbrack (\alpha - 1)\langle r^{- 1}\rangle \right\rbrack^{2}$ in closed form.

**1.6** Use the Gaussian trial function $\psi_{\beta} = e^{- \beta r^{2}}$ to find the optimal $\beta$ and the variational energy. By how much does it exceed $- 1/2$?

**1.7** Using Eq. (1.10), compute the dominance ratio of a one-group PUb slab of half-thickness 60 cm and estimate the number of generations needed to reduce a first-harmonic source error by $10^{- 3}$. Compare with the entropy figure.

**1.8** Given the multiplicity distribution $p_{0},\ldots,p_{6}$ of a fissioning nuclide, write $G(z)$, and express $\bar{\nu}$ and the Diven factor $D = \overline{\nu(\nu - 1)}/{\bar{\nu}}^{2}$ in terms of $G$.
