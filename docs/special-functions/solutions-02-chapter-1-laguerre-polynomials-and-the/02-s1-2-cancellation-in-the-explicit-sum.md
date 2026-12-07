# S1.2 — Cancellation in the explicit sum

The terms of $L_{30}^{(1)}(x)$ are $t_k = (-1)^k\binom{31}{30-k}x^k/k!$, with ratio $|t_{k+1}/t_k| = x(30-k)/[(k+1)(k+2)]$. They grow while this ratio exceeds 1; for $x = 60$ that is up to $k = 22$, where $|t_{22}| = 9.2\times10^{24}$, while $|L_{30}^{(1)}(60)| = 4.65\times10^{11}$: thirteen digits cancel. Each term is computed through $\exp(\ln\Gamma\ldots)$ with a relative error of a few tens of $\epsilon$ (proportional to the size of the exponent), so the error of the sum is $\sim 50\,\epsilon\times 9\times10^{24}/4.7\times10^{11} \approx 0.2$. Observed: $0.23$. The three-term recurrence, by contrast, stays at round-off level for every $x$ ($L_n$ is the dominant solution of its recurrence).

```{runcode} python
:file: special-functions/exercises/ch1_ex2.py
```
