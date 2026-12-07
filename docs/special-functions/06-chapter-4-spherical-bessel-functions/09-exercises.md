# 4.9 Exercises

**Exercise 4.1.** **Rayleigh's formula** [2, §10.49; 14, §14.7]. Derive $j_2$ and $y_2$ in closed form from Rayleigh's formula, and check the cross product $j_2y_1 - j_1y_2 = x^{-2}$ symbolically.

*Program:* `ch4_ex1.py` (self-contained; `python3 ch4_ex1.py`).

```{runcode} python
:file: special-functions/exercises/ch4_ex1.py
```

**Exercise 4.2.** **Where does the upward recurrence fail?** [17] Show that the relative error of upward $j_l(x)$ grows roughly like $\big|y_l(x)/j_l(x)\big|\,\epsilon$ and compare with the table ($l = 10$, $x = 2$: $|y_{10}/j_{10}| = 5\times10^{12}$, so the predicted error is $\approx5\times10^{-4}$; observed $1.8\times10^{-4}$).

*Program:* `ch4_ex2.py` (self-contained; `python3 ch4_ex2.py`).

```{runcode} python
:file: special-functions/exercises/ch4_ex2.py
```

**Exercise 4.3.** **Finite spherical well (deuteron model)** [41, ch. 4; 28, §4.1]. For $V = -V_0$ ($r<1$), $V_0 = 20$, $l=0$, derive the condition $q\cot q = -\kappa$, $q = \sqrt{2(V_0-|E|)}$, $\kappa = \sqrt{2|E|}$, solve it, and reproduce the result with Numerov using the discontinuity treatment of the first course (Problem 2) [1]. *Answer:* two bound states, $E = -16.3537992$ and $E = -5.9978397$.

*Program:* `ch4_ex3.py` (self-contained; `python3 ch4_ex3.py`).

```{runcode} python
:file: special-functions/exercises/ch4_ex3.py
```

**Exercise 4.4.** **Shell model** [38; 39; 40, ch. 2]. Using the zeros from Part A, order the levels $z_{l,s}$ and compute the cumulative occupancy $\sum 2(2l+1)$. *Answer:* $1s(3.142), 1p(4.493), 1d(5.763), 2s(6.283), 1f(6.988), 2p(7.725), 1g(8.183), 2d(9.095), 1h(9.356), 3s(9.425)$; occupancies 2, 8, 18, 20, 34, 40, 58, 68, 90, 92.

*Program:* `ch4_ex4.py` (self-contained; `python3 ch4_ex4.py`).

```{runcode} python
:file: special-functions/exercises/ch4_ex4.py
```

**Exercise 4.5.** **Partial-wave check** [2, §10.60]. Verify numerically $\sum_{l=0}^{L}(2l+1)j_l(x)^2 \to 1$ as $L\to\infty$ for $x = 5$ and $x = 30$; how large must $L$ be? *Answer:* the terms decay rapidly once $l > x$: for $x = 5$ the defect $1-\sum$ is $2\times10^{-7}$ at $L = 10$ and $10^{-14}$ at $L=15$; for $x = 30$ it is $1.3\times10^{-4}$ at $L=35$, $5\times10^{-8}$ at $L=40$ and at round-off level for $L = 50$.

*Program:* `ch4_ex5.py` (self-contained; `python3 ch4_ex5.py`).

```{runcode} python
:file: special-functions/exercises/ch4_ex5.py
```
