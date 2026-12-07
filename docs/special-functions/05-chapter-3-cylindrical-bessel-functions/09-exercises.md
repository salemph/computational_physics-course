# 3.9 Exercises

**Exercise 3.1.** **McMahon's expansion** [2, §10.21(vi)]. Compare the one-term ($\beta$) and two-term approximations with the exact zeros of $J_0$ for $s = 1, 5, 20$. *Answer:* one-term errors $4.9\times10^{-2}$, $8.4\times10^{-3}$, $2.0\times10^{-3}$; two-term errors $4.4\times10^{-3}$, $2.4\times10^{-5}$, $3.4\times10^{-7}$ — an asymptotic expansion in $1/\beta$.

*Program:* `ch3_ex1.py` (self-contained; `python3 ch3_ex1.py`).

```{runcode} python
:file: special-functions/exercises/ch3_ex1.py
```

**Exercise 3.2.** **Miller's starting index.** Find empirically the smallest $M$ that gives $J_5(10)$ to $10^{-13}$, and compare with the Numerical-Recipes rule $M\approx 2\big[(n+\sqrt{40n})/2\big]$ [29, §6.5; 20]. *Answer:* $M = 32$ ($M = 30$ still gives $1.8\times10^{-13}$); the rule gives only $M = 18$ (relative error $5\times10^{-5}$) because it is meant for $x < n$ — here $x = 10 > n = 5$ and the start must lie well above $x$.

*Program:* `ch3_ex2.py` (self-contained; `python3 ch3_ex2.py`).

```{runcode} python
:file: special-functions/exercises/ch3_ex2.py
```

**Exercise 3.3.** **Annular well** $0.5 < r < 1$ (both walls hard), $m = 0$. Show that the eigenvalue condition is $J_0(ka)Y_0(k) - J_0(k)Y_0(ka) = 0$, and that for a thin annulus $k_1\approx\pi/(1-a)$. Then solve it with Numerov — no special start is needed, since $r=0$ is excluded. *Answer:* $k_1 = 6.246061839$, $E = 19.5066442$ (thin-annulus estimate $k = 6.283$).

*Program:* `ch3_ex3.py` (self-contained; `python3 ch3_ex3.py`).

```{runcode} python
:file: special-functions/exercises/ch3_ex3.py
```

**Exercise 3.4.** **Fault theory** [16, ch. 3]. For $m=1$, show that the ratio of the regular to the irregular solution at $r = h$ is $h^2$, and explain the observed order 2.

*Program:* `ch3_ex4.py` (self-contained; `python3 ch3_ex4.py`).

```{runcode} python
:file: special-functions/exercises/ch3_ex4.py
```

**Exercise 3.5.** **Degeneracies** [37]. List the first ten levels of the circular well with their degeneracy (1 for $m=0$, 2 otherwise) and compare with the spectrum of a square box of the same area.

*Program:* `ch3_ex5.py` (self-contained; `python3 ch3_ex5.py`).

```{runcode} python
:file: special-functions/exercises/ch3_ex5.py
```
