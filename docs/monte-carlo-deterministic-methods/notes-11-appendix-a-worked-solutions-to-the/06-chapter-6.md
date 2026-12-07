# Chapter 6

**6.1 Truncation errors.** With $r = \tau/\mu$: $e^{- r} = 1 - r + \frac{r^{2}}{2} - \frac{r^{3}}{6} + \ldots$; the step scheme $\frac{1}{1 + r} = 1 - r + r^{2} - r^{3} + \ldots$ differs by $\frac{r^{2}}{2}$; diamond $\frac{1 - r/2}{1 + r/2} = 1 - r + \frac{r^{2}}{2} - \frac{r^{3}}{4} + \ldots$ differs by $\frac{r^{3}}{12}$. Over $T/\tau$ cells the local errors accumulate to $O(r)$ and $O\left( r^{2} \right)$: global orders 1 and 2 (stability lets the errors add rather than multiply).

*Program:* `exercises/ex6_1.py` (self-contained; `python3 ex6_1.py`).

```{runcode} python
:file: mc/code/exercises/ex6_1.py
```

**6.2 Bernoulli diagnostics.** With score 1 with probability $p$: $R^{2} = \frac{1 - p}{Np} \approx \frac{1}{Np}$ and $VOV \approx \frac{1}{Np}$. For $p = e^{- 10}$, $N = 2000$: $Np = 0.091$, $R \approx 3.3$, $VOV \approx 11$ — the *expected* values. In Table 6.2 the means are taken over replicas that actually scored (mostly exactly one score), for which $R \approx 1$ and $VOV \approx 1$: the diagnostics are themselves biased when the event is that rare, but both are still ten times the acceptance limit of 0.1.

*Program:* `exercises/ex6_2.py` (self-contained; `python3 ex6_2.py`).

```{runcode} python
:file: mc/code/exercises/ex6_2.py
```

**6.3 GCI for diffusion.** With 80, 160, 320 cells: $k = 0.90723218$, $0.90722400$, $0.90722196$; $p = 2.000$, $GCI = 1.25 \times \left| k_{320} - k_{160} \right|/k_{320}/\left( 2^{2} - 1 \right) = 9.4 \times 10^{- 7}$, i.e. a band of $\pm 8.5 \times 10^{- 7}$ in $k$. The exact diffusion eigenvalue 0.90722127 differs from $k_{320}$ by $6.8 \times 10^{- 7}$: inside the band. (The transport value 1.0 is of course far outside: GCI measures discretisation error only.)

*Program:* `exercises/ex6_3.py` (self-contained; `python3 ex6_3.py`).

```{runcode} python
:file: mc/code/exercises/ex6_3.py
```

**6.4 Sampling error of a coverage frequency.** A frequency estimated from 1000 independent replicas with true value 0.683 has standard deviation $\sqrt{0.683 \times 0.317/1000} = 0.0147$; the observed 0.660–0.690 lie within $1.6\sigma$ of 0.683. Coverage of 0.096 is $40\sigma$ away: a genuine failure.

*Program:* `exercises/ex6_4.py` (self-contained; `python3 ex6_4.py`).

```{runcode} python
:file: mc/code/exercises/ex6_4.py
```
