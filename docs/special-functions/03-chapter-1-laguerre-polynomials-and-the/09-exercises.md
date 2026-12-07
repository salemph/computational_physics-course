# 1.9 Exercises

**Exercise 1.1.** **Exactness of Gauss–Laguerre** [21; 2, §3.5(v)]. Show that an $n$-point rule integrates $x^ke^{-x}$ exactly for $k\le 2n-1$. Verify numerically for $n=20$. *Answer:* relative error $4\times10^{-16}$ for $k=39$ and $7\times10^{-12}$ for $k=40$.

*Program:* `ch1_ex1.py` (self-contained; `python3 ch1_ex1.py`).

```{runcode} python
:file: special-functions/exercises/ch1_ex1.py
```

**Exercise 1.2.** **Cancellation in the explicit sum** [18, ch. 2]. Estimate the largest term of the explicit sum of $L_{30}^{(1)}(x)$ and explain why the relative error at $x=60$ is of order $10^{-1}$. *Hint:* the terms are $\binom{31}{30-k}x^k/k!$; for $x = 60$ they grow up to $k = 22$, where the largest term is $\approx 9\times10^{24}$, against $|L_{30}^{(1)}(60)|\approx 4.7\times10^{11}$. Each term is computed with a relative error of a few tens of $\epsilon$ (it goes through $\exp\ln\Gamma$), so the error of the sum is $\sim 50\,\epsilon\times 9\times10^{24}/4.7\times10^{11}\approx 0.2$ — observed $0.23$.

*Program:* `ch1_ex2.py` (self-contained; `python3 ch1_ex2.py`).

```{runcode} python
:file: special-functions/exercises/ch1_ex2.py
```

**Exercise 1.3.** **$\langle r^2\rangle$** [26, §3]. Compute $\langle r^2\rangle$ for the $3d$ state with the program and compare with $\frac{n^2}{2}[5n^2+1-3l(l+1)]$. *Answer:* 125.999999999 vs 126.

*Program:* `ch1_ex3.py` (self-contained; `python3 ch1_ex3.py`).

```{runcode} python
:file: special-functions/exercises/ch1_ex3.py
```

**Exercise 1.4.** **Hydrogen-like ions** [26; 28, §4.2]. Generalise the code to nuclear charge $Z$ (change $2/r\to 2Z/r$ in $k^2$, in the Frobenius recurrence and in $R_{nl}$). Verify $E_n = -Z^2/2n^2$ for He$^+$ ($Z=2$), and explain why the box can be taken $Z$ times smaller.

*Program:* `ch1_ex4.py` (self-contained; `python3 ch1_ex4.py`).

```{runcode} python
:file: special-functions/exercises/ch1_ex4.py
```

**Exercise 1.5.** **Screened Coulomb (Yukawa) potential** $V = -e^{-r/D}/r$, $D = 10$ [31]. There is no closed form. Near the origin $V = -1/r + 1/D - r/(2D^2) + \dots$: a Coulomb potential raised by $1/D$. (a) Start Numerov with the Coulomb Frobenius series at the shifted energy $E\to E - 1/D$ and compute the ground state for $h = 0.02$, $0.01$, $0.005$. (b) Explain why the result does not converge to the right value, and cure it with the exact Frobenius series of the Yukawa potential ($e^{-r/D}/r = \sum_j c_jr^{j-1}$, $c_j = (-1/D)^j/j!$, so $k(k+2l+1)a_k = -2\sum_j c_ja_{k-1-j} - 2Ea_{k-2}$). *Answer:* (a) $E(0.02) = -0.40704107$, $E(0.01) = -0.40704420$, $E(0.005) = -0.40704468$, Richardson $-0.40704441$: converged in $h$ but wrong by $1.4\times10^{-5}$ — the neglected $r/(2D^2)$ term is an $h$-independent start error (the start fault of Part 0), which Richardson extrapolation cannot remove. (b) With the exact series $E(0.02) = -0.40705803$, $E(0.01) = -0.40705803$: $E_0 = -0.4070580$ (compare: $-0.5$ unscreened; first-order perturbation $-0.5 + 1/D = -0.4$; high-precision tabulations of this potential give $-0.407058$ [31]).

*Program:* `ch1_ex5.py` (self-contained; `python3 ch1_ex5.py`).

```{runcode} python
:file: special-functions/exercises/ch1_ex5.py
```

**Exercise 1.6.** **Naive start, theory** [16, ch. 3]. Show that $\lim_{r\to0}(k^2u)$ equals $2Z$ for $l=0$ (with $u'(0)=1$) and $-2a$ for $l=1$ with $u = ar^2+\dots$, and use the argument of Part 0 to predict orders 2 and 3.

*Program:* `ch1_ex6.py` (self-contained; `python3 ch1_ex6.py`).

```{runcode} python
:file: special-functions/exercises/ch1_ex6.py
```
