# Chapter 1

**1.1 Uniform point in a sphere; point on its surface.** The fraction of volume inside radius $r$ is $F(r) = r^{3}/R^{3}$. Setting $F(r) = \xi$ gives $r = R\xi^{1/3}$; the direction of the position vector is isotropic, $\mu = 2\xi_{2} - 1$, $\varphi = 2\pi\xi_{3}$. A point *on* the surface has $r = R$ and the same isotropic $(\mu,\varphi)$, because the area element $R^{2}\, d\mu\, d\varphi$ is uniform in $\mu$ and $\varphi$. (Sampling $\theta$ uniformly instead of $\mu$ would crowd points at the poles — a common error.)

*Program:* `exercises/ex1_1.py` (self-contained; `python3 ex1_1.py`).

```{runcode} python
:file: mc/code/exercises/ex1_1.py
```

**1.2 Collision versus absorption estimator.** The collision density is $\Sigma_{t}\phi$ and the absorption density $\Sigma_{a}\phi$. The expectations are $\int\frac{\nu\Sigma_{f}}{\Sigma_{t}}\Sigma_{t}\phi\, dV = \int\nu\Sigma_{f}\phi\, dV$ and $\int\frac{\nu\Sigma_{f}}{\Sigma_{a}}\Sigma_{a}\phi\, dV = \int\nu\Sigma_{f}\phi\, dV$: identical. Which variance is smaller depends on leakage. In a large, highly scattering system ($\Sigma_{a} \ll \Sigma_{t}$, little leakage) almost every history ends in an absorption, so the absorption estimator scores a nearly constant $\nu\Sigma_{f}/\Sigma_{a}$, while the number of collisions — and with it the collision estimator — fluctuates geometrically: the **absorption** estimator has the smaller variance (in an infinite medium its variance is zero). In a small, leaky system the absorption estimator scores rarely, with a large value, and the **collision** estimator wins. The program below finds the variance ratio absorption/collision to be 0.11 for a 20 cm thick slab with $\Sigma_{a}/\Sigma_{t} = 0.05$, but 6.9 for a 0.6 cm slab. The track-length estimator $\sum\nu\Sigma_{f}\ell$ is usually best in optically thin regions; production codes combine the three estimators of $k$.

*Program:* `exercises/ex1_2.py` (self-contained; `python3 ex1_2.py`).

```{runcode} python
:file: mc/code/exercises/ex1_2.py
```

**1.3 Pure absorber.** The score is 1 with probability $p = e^{- T}$ and 0 otherwise, so $\sigma^{2} = p(1 - p)$ and the relative error of the mean is $R = \sqrt{(1 - p)/(Np)}$. For $R = 0.01$, $N = (1 - p)/\left( 10^{- 4}p \right)$: $T = 2$: $6.4 \times 10^{4}$; $T = 5$: $1.5 \times 10^{6}$; $T = 10$: $2.2 \times 10^{8}$ histories. The cost grows as $e^{T}$ — the deep-penetration problem in its simplest form.

*Program:* `exercises/ex1_3.py` (self-contained; `python3 ex1_3.py`).

```{runcode} python
:file: mc/code/exercises/ex1_3.py
```

**1.4 Survival biasing and Russian roulette are unbiased.** At a collision the analog game continues with weight 1 with probability $c$, expected outgoing weight $c$; implicit capture continues with weight $c$ with certainty — same expectation, so every tally has the same mean. Russian roulette keeps a particle of weight $w < w_{low}$ with probability $w/w_{s}$ and gives it weight $w_{s}$: expected weight $\left( w/w_{s} \right)w_{s} = w$. Both games preserve the expected weight at every step, hence the expected score. For a pure absorber $c = 0$: implicit capture sets $w = 0$ at the first collision, analog kills the particle — both score only uncollided transmission, with the same variance and cost, so the FOM is unchanged.

*Program:* `exercises/ex1_4.py` (self-contained; `python3 ex1_4.py`).

```{runcode} python
:file: mc/code/exercises/ex1_4.py
```

**1.5 Local energy and its variance.** With $\psi = e^{- \alpha r}$, $\nabla^{2}\psi = \left( \alpha^{2} - 2\alpha/r \right)\psi$, so $H\psi/\psi = - \frac{1}{2}\left( \alpha^{2} - 2\alpha/r \right) - 1/r = - \alpha^{2}/2 + (\alpha - 1)/r$. Under the density $\propto r^{2}e^{- 2\alpha r}$ (normalised: $4\alpha^{3}r^{2}e^{- 2\alpha r}$), $\langle r^{- 1}\rangle = \alpha$ and $\langle r^{- 2}\rangle = 2\alpha^{2}$. Hence $E(\alpha) = - \alpha^{2}/2 + (\alpha - 1)\alpha = \alpha^{2}/2 - \alpha$ and $\operatorname{Var}\left( E_{L} \right) = (\alpha - 1)^{2}\left( \langle r^{- 2}\rangle - \langle r^{- 1}\rangle^{2} \right) = \alpha^{2}(\alpha - 1)^{2}$. Check against Table 1.2: $\alpha = 0.9$: $0.0081$ (measured 0.0082); $\alpha = 0.6$: 0.0576 (0.0523); $\alpha = 1.4$: 0.314 (0.291). The measured values are slightly low for $\alpha$ far from 1 because the $1/r$ score has a long tail that a finite Metropolis run undersamples — Section 1.7, “heavy tails”.

*Program:* `exercises/ex1_5.py` (self-contained; `python3 ex1_5.py`).

```{runcode} python
:file: mc/code/exercises/ex1_5.py
```

**1.6 Gaussian trial function.** With $\psi = e^{- \beta r^{2}}$: $\langle T\rangle = 3\beta/2$ and $\langle V\rangle = - 2\sqrt{2\beta/\pi}$, so $E(\beta) = \frac{3\beta}{2} - 2\sqrt{\frac{2\beta}{\pi}}$. Setting $dE/d\beta = 0$: $\beta^{*} = 8/(9\pi) = 0.28294$, $E^{*} = - 4/(3\pi) = - 0.42441$ hartree, which lies $0.0756$ hartree (15%) above the exact $- 1/2$ — the variational bound is strict when the trial function has the wrong shape (no cusp at $r = 0$, wrong tail). Var$\left( E_{L} \right)$ is non-zero for every $\beta$.

*Program:* `exercises/ex1_6.py` (self-contained; `python3 ex1_6.py`).

```{runcode} python
:file: mc/code/exercises/ex1_6.py
```

**1.7 Dominance ratio.** For PUb, $D = 1/(3 \times 0.3264) = 1.0212$ cm, $L^{2} = D/\Sigma_{a} = 10.09$ cm$^{2}$. With the Marshak extrapolation $a + \frac{2}{3}\lambda_{tr} = 62.04$ cm, $B_{0} = \pi/(2 \times 62.04) = 0.02532$ cm$^{- 1}$ and, from Eq. (1.10), $DR = \left( 1 + L^{2}B_{0}^{2} \right)/\left( 1 + 9L^{2}B_{0}^{2} \right) = 0.951$. Reducing a first-harmonic error by $10^{- 3}$ needs $g = \ln 10^{- 3}/\ln 0.951 \approx 138$ generations, consistent with the ≈ 100 generations the Shannon entropy needed to flatten in Section 1.7 (the starting error was not purely first harmonic).

*Program:* `exercises/ex1_7.py` (self-contained; `python3 ex1_7.py`).

```{runcode} python
:file: mc/code/exercises/ex1_7.py
```

**1.8 Multiplicity generating function.** $G(z) = \sum_{\nu = 0}^{6}p_{\nu}z^{\nu}$, $G(1) = 1$. $G\prime(1) = \sum\nu p_{\nu} = \bar{\nu}$; $G''(1) = \sum\nu(\nu - 1)p_{\nu} = \overline{\nu(\nu - 1)}$. Diven factor $D = G''(1)/\left\lbrack G\prime(1) \right\rbrack^{2}$. Variance of $\nu$: $G''(1) + G\prime(1) - G\prime(1)^{2}$.

*Program:* `exercises/ex1_8.py` (self-contained; `python3 ex1_8.py`).

```{runcode} python
:file: mc/code/exercises/ex1_8.py
```
