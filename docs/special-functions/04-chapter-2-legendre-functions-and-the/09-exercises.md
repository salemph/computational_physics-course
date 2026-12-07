# 2.9 Exercises

**Exercise 2.1.** **Gauss–Legendre exactness** [21; 2, §3.5(v)]. Show that the $n$-point rule is exact for degree $2n-1$; verify that the 30-point rule integrates $x^{58}$ exactly. *Answer:* error $3.5\times10^{-17}$. (The first power that is not exact, $x^{60}$, has the theoretical error $2^{61}(30!)^4/[61\,(60!)^2] = 2.7\times10^{-18}$, below round-off; the failure becomes visible at $x^{70}$, $3\times10^{-14}$.)

*Program:* `ch2_ex1.py` (self-contained; `python3 ch2_ex1.py`).

```{runcode} python
:file: special-functions/exercises/ch2_ex1.py
```

**Exercise 2.2.** **Addition theorem** [2, §14.30; 14, ch. 16]. Verify numerically $\sum_{m=-l}^{l}|Y_{lm}(\theta,\phi)|^2 = (2l+1)/4\pi$ for $l=5$, $\theta=0.7$ using `plm_bar`. *Answer:* $0.8753521870054248$ vs $0.8753521870054244$.

*Program:* `ch2_ex2.py` (self-contained; `python3 ch2_ex2.py`).

```{runcode} python
:file: special-functions/exercises/ch2_ex2.py
```

**Exercise 2.3.** **Why does the Runge function converge slowly?** [23] Relate the convergence rate of Gauss–Legendre for $1/(1+25x^2)$ to the Bernstein ellipse through the poles $\pm i/5$, and estimate the rate $\rho^{-2n}$ with $\rho = 0.2+\sqrt{1.04} = 1.2198$. *Answer:* $\rho^{-80} = 1.3\times10^{-7}$, in agreement with the computed error $1.3\times10^{-7}$ at $n=40$.

*Program:* `ch2_ex3.py` (self-contained; `python3 ch2_ex3.py`).

```{runcode} python
:file: special-functions/exercises/ch2_ex3.py
```

**Exercise 2.4.** **Rotor in an electric field (Stark effect / hindered rotor)** [34; 35]. Add $\beta\cos\theta$ to the angular Hamiltonian ($m=0$): $u'' + [\lambda + \tfrac14 + \tfrac{1}{4\sin^2\theta} - \beta\cos\theta]u = 0$. (a) Show that second-order perturbation theory gives $\lambda_0 \approx -\beta^2/6$. (b) Compute $\lambda_0$ for $\beta = 0.1$ and $1$. (c) **Trap:** the Frobenius series must now include the expansion of $\cos\theta$ about each pole (different signs at the two poles); a series that ignores it gives an answer that is wrong by about 40 % and does not improve when $h$ is refined. *Answer:* $\lambda_0 = -0.0016656495$ ($\beta=0.1$; perturbation theory $-0.0016667$), $\lambda_0 = -0.157663483$ ($\beta = 1$), confirmed by diagonalising the Hamiltonian in the basis $\bar P_l^0$, $l<40$, where $\langle l|\cos\theta|l+1\rangle = (l+1)/\sqrt{(2l+1)(2l+3)}$.

*Program:* `ch2_ex4.py` (self-contained; `python3 ch2_ex4.py`).

```{runcode} python
:file: special-functions/exercises/ch2_ex4.py
```

**Exercise 2.5.** **The $m=0$ fault, theory** [16, ch. 3]. Show that for $m=0$ the irregular solution behaves as $\theta^{1/2}\ln\theta$ and explain why the eigenvalue error does not tend to zero: the ratio of regular to irregular solution at $\theta\approx h$ is $1/|\ln h|$ instead of a positive power of $h$, and the contamination amplitude also involves the $h$-independent defect $\delta$. The table shows that the error in fact settles at a constant, $\approx1.7\times10^{-2}$.

*Program:* `ch2_ex5.py` (self-contained; `python3 ch2_ex5.py`).

```{runcode} python
:file: special-functions/exercises/ch2_ex5.py
```
