# 1.2 (b) Analytical scheme

**Expected value of the collision estimator.** Let $C\left( \mathbf{r} \right)$ be the collision density (collisions per cm$^{3}$ per source neutron). Since $C = \Sigma_{t}\phi$, the score $\nu\Sigma_{f}/\Sigma_{t}$ per collision has expectation

$$E\left\lbrack \sum_{\text{coll}}^{}\frac{\nu\Sigma_{f}}{\Sigma_{t}} \right\rbrack = \int\frac{\nu\Sigma_{f}}{\Sigma_{t}}C\, dV = \int\nu\Sigma_{f}\phi\, dV, \tag{1.6}$$

the number of fission neutrons produced per source neutron, i.e. the generation multiplication. Dividing by the number of starters gives $k_{g}$ — the estimator used in our codes.

**Survival biasing (implicit capture).** Instead of killing a neutron with probability $\Sigma_{a}/\Sigma_{t}$, multiply its weight by $c = \Sigma_{s}/\Sigma_{t}$ at every collision. The expected weight leaving a collision is unchanged ($c \cdot 1$), so the estimator remains unbiased; the variance falls because the absorption “coin flip” is removed. When the weight falls below $w_{low}$, **Russian roulette** keeps the neutron with probability $w/w_{s}$ and resets its weight to $w_{s}$ — again preserving the expectation \[1, Sec. 7-6\], \[4\].

**Variational principle (hydrogen).** For any normalisable trial function $\psi_{\alpha}$,

$$E(\alpha) = \frac{\langle\psi_{\alpha}|H|\psi_{\alpha}\rangle}{\langle\psi_{\alpha}|\psi_{\alpha}\rangle} = \int\frac{\left| \psi_{\alpha} \right|^{2}}{\int\left| \psi_{\alpha} \right|^{2}}\, E_{L}\left( \mathbf{r} \right)\, d^{3}r\  \geq \ E_{0},\quad\quad E_{L} = \frac{H\psi_{\alpha}}{\psi_{\alpha}}. \tag{1.7}$$

$E(\alpha)$ is the mean of the *local energy* over $\left| \psi_{\alpha} \right|^{2}$, which Metropolis sampling delivers without knowing the normalisation \[2, Sec. 8.1\], \[6\]. For $\psi_{\alpha} = e^{- \alpha r}$:

$$E_{L}(r) = - \frac{\alpha^{2}}{2} + \frac{\alpha - 1}{r},\quad\quad E(\alpha) = \frac{\alpha^{2}}{2} - \alpha. \tag{1.8}$$

At $\alpha = 1$ the trial function is the exact eigenfunction, $E_{L} \equiv - 1/2$ everywhere and $\operatorname{Var}\left( E_{L} \right) = 0$: the **zero-variance property**. The same principle — the score is constant when the sampling density equals the importance — underlies zero-variance transport games \[2, Sec. 6.5\] and the CADIS method of Chapter 8.
