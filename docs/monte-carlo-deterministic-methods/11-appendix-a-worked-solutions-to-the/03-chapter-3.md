# Chapter 3

**3.1 Homogeneous solution and stability of the** $E_{n}$ **recurrence.** The homogeneous recurrence $y_{n + 1} = - \frac{x}{n}y_{n}$ has the solution $y_{n} = \frac{( - x)^{n - 1}}{(n - 1)!}y_{1}$, i.e. $\propto ( - x)^{n}/n!$. An error committed at step $m$ evolves as this homogeneous solution, so in forward recurrence it is multiplied by $\prod_{j = m}^{n - 1}(x/j)$: once $n > x$ every factor is below one and the error decays faster than $E_{n}(x)$ itself (which falls only like $e^{- x}/(x + n)$). Hence $E_{n}$ is the *dominant* solution in the forward direction, and forward recurrence is stable; backward the multipliers $j/x$ exceed one for $j > x$ and the error grows — exactly what the figure of Section 3.6 shows.

*Program:* `exercises/ex3_1.py` (self-contained; `python3 ex3_1.py`).

```{runcode} python
:file: mc/code/exercises/ex3_1.py
```

**3.2 Cost of skip-ahead.** Writing $k = \sum_{j}^{}k_{j}2^{j}$ with $\lfloor\log_{2}k\rfloor + 1$ bits, square-and-multiply performs one squaring per bit and one extra multiplication per non-zero bit: at most $2\lceil\log_{2}k\rceil$ products. For $k = 10^{12}$ (40 bits, 13 of them non-zero): 40 squarings + 13 multiplications + 1 final product with $x_{n}$ = 54 modular products, against $10^{12}$ for stepping.

*Program:* `exercises/ex3_2.py` (self-contained; `python3 ex3_2.py`).

```{runcode} python
:file: mc/code/exercises/ex3_2.py
```

**3.3 Collision orders needed for** $10^{- 6}$**.** With $T_{n} \approx T_{10}\rho^{\, n - 10}$, $T_{10} = 0.003362$, $\rho = 0.704717$, the tail after $N$ is $T_{N}\rho/(1 - \rho)$. Requiring it below $10^{- 6}$ gives $N \geq 10 + \ln\left\lbrack 10^{- 6}(1 - \rho)/\left( \rho T_{10} \right) \right\rbrack/\ln\rho \approx 35.7$, i.e. **36 collision orders**.

*Program:* `exercises/ex3_3.py` (self-contained; `python3 ex3_3.py`).

```{runcode} python
:file: mc/code/exercises/ex3_3.py
```

**3.4 Infinite-medium Neumann series.** A unit isotropic source gives uncollided collision density 1 (per cm³ per source neutron, all neutrons collide eventually); each collision re-emits a fraction $c$, so the $n$-th collision density is $c^{n}$. The total collision density is $\sum c^{n} = 1/(1 - c)$ and $\phi =$ collision density$/\Sigma_{t} = \frac{1}{\Sigma_{t}(1 - c)} = \frac{1}{\Sigma_{a}}$. The series converges because $\rho = c < 1$, the infinite-medium spectral radius of source iteration.

*Program:* `exercises/ex3_4.py` (self-contained; `python3 ex3_4.py`).

```{runcode} python
:file: mc/code/exercises/ex3_4.py
```

**3.5 Sturm sequence.** Gaussian elimination without pivoting on the tridiagonal $\mathbf{H} - \lambda\mathbf{I}$ produces pivots $q_{1} = d_{1} - \lambda$, $q_{i} = \left( d_{i} - \lambda \right) - e^{2}/q_{i - 1}$. Then $\mathbf{H} - \lambda\mathbf{I} = \mathbf{L}\mathbf{D}\mathbf{L}^{T}$ with $\mathbf{D} = \operatorname{diag}\left( q_{i} \right)$. By Sylvester’s law of inertia $\mathbf{H} - \lambda\mathbf{I}$ and $\mathbf{D}$ have the same number of negative eigenvalues, so the number of negative pivots equals the number of eigenvalues of $\mathbf{H}$ below $\lambda$ — the counting function used for bisection in fd_hydrogen.f90.

*Program:* `exercises/ex3_5.py` (self-contained; `python3 ex3_5.py`).

```{runcode} python
:file: mc/code/exercises/ex3_5.py
```
