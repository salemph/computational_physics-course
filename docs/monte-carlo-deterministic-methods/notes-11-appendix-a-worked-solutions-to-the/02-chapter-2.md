# Chapter 2

**2.1** $P_{1}$ **equations and Marshak.** For $N = 1$, Eq. (2.3) with $l = 0$: $J\prime + \Sigma_{a}\phi = Q$; with $l = 1$: $\frac{1}{3}\phi\prime + \Sigma_{t}J = 0$, i.e. $J = - D\phi\prime$. With $\psi = \frac{1}{2}(\phi + 3\mu J)$, the partial current entering through the right face is $J^{-} = \int_{- 1}^{0}|\mu|\psi\, d\mu = \frac{\phi}{4} - \frac{J}{2}$. Setting $J^{-} = 0$ gives $J = \phi/2$, i.e. $- D\phi\prime = \phi/2$, the Marshak condition $\phi/2 + D\phi\prime = 0$ used in diff1d and in the DSA solver.

*Program:* `exercises/ex2_1.py` (self-contained; `python3 ex2_1.py`).

```{runcode} python
:file: mc/code/exercises/ex2_1.py
```

**2.2 From the generating function.** At $\mu = 1$: $\left( 1 - 2t + t^{2} \right)^{- 1/2} = (1 - t)^{- 1} = \sum t^{l}$, so $P_{l}(1) = 1$. Replacing $\mu \rightarrow - \mu$, $t \rightarrow - t$ leaves the left side unchanged, so $P_{l}( - \mu)( - t)^{l} = P_{l}(\mu)t^{l}$, i.e. $P_{l}( - \mu) = ( - 1)^{l}P_{l}(\mu)$. Differentiating $g = \left( 1 - 2\mu t + t^{2} \right)^{- 1/2}$ in $t$: $\left( 1 - 2\mu t + t^{2} \right)\,\partial_{t}g = (\mu - t)g$. Inserting the series and equating the coefficients of $t^{l}$ gives $(l + 1)P_{l + 1} - 2\mu lP_{l} + (l - 1)P_{l - 1} = \mu P_{l} - P_{l - 1}$, i.e. Eq. (2.2).

*Program:* `exercises/ex2_2.py` (self-contained; `python3 ex2_2.py`).

```{runcode} python
:file: mc/code/exercises/ex2_2.py
```

**2.3 Gauss exactness.** Let $p$ have degree $\leq 2N - 1$. Divide by $P_{N}$: $p = qP_{N} + r$ with $\deg q,\deg r \leq N - 1$. Then $\int_{- 1}^{1}p = \int qP_{N} + \int r = \int r$ by orthogonality of $P_{N}$ to all lower-degree polynomials, and $\sum w_{n}p\left( \mu_{n} \right) = \sum w_{n}r\left( \mu_{n} \right)$ because $P_{N}\left( \mu_{n} \right) = 0$; the $N$-point interpolatory rule integrates the degree-$(N - 1)$ polynomial $r$ exactly. A double-Gauss rule applies an $N/2$-point Gauss rule on each half-range; if $\psi$ is a polynomial of degree $\leq N - 2$ on $\lbrack 0,1\rbrack$ then $\mu\psi$ has degree $\leq N - 1 \leq 2(N/2) - 1$ and the half-range moment is exact, *even though* $\psi$ jumps at $\mu = 0$.

*Program:* `exercises/ex2_3.py` (self-contained; `python3 ex2_3.py`).

```{runcode} python
:file: mc/code/exercises/ex2_3.py
```

**2.4 Diamond-difference transmission.** With $q = 0$, Eq. (2.8) gives $\psi_{c} = \frac{2\mu/\Delta}{\Sigma_{t} + 2\mu/\Delta}\psi_{in}$ and $\psi_{out} = 2\psi_{c} - \psi_{in} = \frac{1 - \tau/2\mu}{1 + \tau/2\mu}\psi_{in}$. The \[1/1\] Padé approximant of $e^{- x}$ is $(1 - x/2)/(1 + x/2)$: identical with $x = \tau/\mu$. It is second-order accurate for small $x$, but negative for $x > 2$. The step-characteristic scheme uses the exact solution for a flat source, $\psi_{out} = \psi_{in}e^{- x} + \frac{q}{\Sigma_{t}}\left( 1 - e^{- x} \right)$: always positive, first-order accurate in thin cells.

*Program:* `exercises/ex2_4.py` (self-contained; `python3 ex2_4.py`).

```{runcode} python
:file: mc/code/exercises/ex2_4.py
```

**2.5 Fourier analysis.** Insert $\phi^{\ell} = \omega^{\ell}e^{i\lambda\Sigma_{t}x}$ into an infinite-medium sweep: $\psi = \frac{c\Sigma_{t}\phi/2}{\Sigma_{t}(1 + i\lambda\mu)}$, and $\int_{- 1}^{1}\psi\, d\mu = c\phi\int_{0}^{1}\frac{d\mu}{1 + \lambda^{2}\mu^{2}} = c\frac{\arctan\lambda}{\lambda}\phi$: Eq. (2.9). With $\Sigma_{t} = 1$ and $A = \arctan\lambda/\lambda$, the sweep gives $\phi^{\ell + 1/2} = cA\,\phi^{\ell}$. The DSA correction solves $\left( \lambda^{2}/3 + 1 - c \right)f = c\left( \phi^{\ell + 1/2} - \phi^{\ell} \right) = c(cA - 1)\phi^{\ell}$ (diffusion operator with $D = 1/3$, $\Sigma_{a} = 1 - c$, applied to the Fourier mode). Hence $\phi^{\ell + 1} = \phi^{\ell + 1/2} + f = \left\lbrack cA - c(1 - cA)/\left( \lambda^{2}/3 + 1 - c \right) \right\rbrack\phi^{\ell}$, Eq. (2.10) \[8, Sec. 2\]. For $c = 1$ it becomes $A - 3(1 - A)/\lambda^{2}$, whose modulus is largest at $\lambda^{*} \approx 2.53$ with value 0.22467: the worst-converging mode is a wavelength of about $2\pi/2.53 \approx 2.5$ mean free paths — neither flat (handled by diffusion) nor rapidly varying (damped by transport).

*Program:* `exercises/ex2_5.py` (self-contained; `python3 ex2_5.py`).

```{runcode} python
:file: mc/code/exercises/ex2_5.py
```

**2.6 Case eigenvalue for** $c = 0.8$**.** Solving $1 = 0.8\,\nu_{0}\tanh^{- 1}\left( 1/\nu_{0} \right)$ gives $\nu_{0} = 1.40763$, $1/\nu_{0} = 0.71041$ (mfp$^{- 1}$), against the diffusion value $\sqrt{3(1 - c)} = 0.77460$: diffusion over-estimates the decay rate by 9%. For $c \rightarrow 1$, $\nu_{0} \rightarrow \infty$ and the expansion $\tanh^{- 1}\left( 1/\nu_{0} \right) = 1/\nu_{0} + 1/\left( 3\nu_{0}^{3} \right) + \ldots$ gives $1 - c \approx c/\left( 3\nu_{0}^{2} \right)$, i.e. $1/\nu_{0} \approx \sqrt{3(1 - c)}$: the two agree because long-wavelength transport solutions are diffusive.

*Program:* `exercises/ex2_6.py` (self-contained; `python3 ex2_6.py`).

```{runcode} python
:file: mc/code/exercises/ex2_6.py
```

**2.7 Diffusion critical half-thickness of Ua.** $D = 1.0212$ cm, $B^{2} = \left( \nu\Sigma_{f} - \Sigma_{a} \right)/D$, $B = 0.30965$ cm$^{- 1}$. (a) Marshak: $\tan(Ba) = 1/(2DB)$ gives $a = 3.2516$ cm, **13% larger** than the exact 2.872934 cm. (b) Extrapolation distance: $a = \pi/(2B) - 0.7104\lambda_{tr} = 2.8963$ cm, only **0.8% larger**. The transport-corrected extrapolation length \[3, Eq. 5-14\] removes most of the boundary error; the Marshak condition (natural for $P_{1}$, used in our code) is cruder — this explains much of the 9% $k$ error of Table 2.3.

*Program:* `exercises/ex2_7.py` (self-contained; `python3 ex2_7.py`).

```{runcode} python
:file: mc/code/exercises/ex2_7.py
```

**2.8 Spherical** $S_{N}$**.** $\frac{\mu}{r^{2}}\partial_{r}\left( r^{2}\psi \right) + \frac{1}{r}\partial_{\mu}\left\lbrack \left( 1 - \mu^{2} \right)\psi \right\rbrack + \Sigma_{t}\psi = q$ (conservative form) \[1, Sec. 4-4\]. The $\mu$-derivative is differenced with angular-redistribution coefficients $\alpha_{n \pm 1/2}$ fixed by requiring that a flat flux be preserved; the sweep in angle starts at $\mu = - 1$, where the redistribution term vanishes. The starting direction is solved as a slab-like equation, then the angular diamond relation $\psi_{n} = \frac{1}{2}\left( \psi_{n - 1/2} + \psi_{n + 1/2} \right)$ advances to the next ordinate. At $r = 0$ the inward-moving flux is reflected.

*Program:* `exercises/ex2_8.py` (self-contained; `python3 ex2_8.py`).

```{runcode} python
:file: mc/code/exercises/ex2_8.py
```
