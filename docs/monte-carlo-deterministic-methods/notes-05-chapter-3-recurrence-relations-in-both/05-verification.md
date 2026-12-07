# 3.5 (e) Verification

**Legendre recurrence against its generating function** ($\mu = 0.7$, $t = 0.5$):

| $L$                                                                          | **5**                 | **10**                | **20**                | **40**                 | **60** |
|------------|------------|------------|------------|------------|------------|
| $\vert \sum_{l \leq L}^{}P_{l}t^{l} - \left( 1 - 2\mu t + t^{2} \right)^{- 1/2}\vert $ | $8.8 \times 10^{- 4}$ | $1.5 \times 10^{- 4}$ | $6.0 \times 10^{- 8}$ | $2.4 \times 10^{- 14}$ | 0      |

**Exponential integrals.** The forward values agree with SciPy’s `expn` to 15–16 significant figures for $x = 0.5$, 5 and 20 and all $n \leq 30$.

**Skip-ahead.** $10^{6}$ single steps take 0.30 s in Python; the jump takes $2 \times 10^{- 5}$ s and gives the identical state.

**Neumann series — Monte Carlo against the collision-probability recurrence** ($T = 2$ mfp, $c = 0.9$, $10^{6}$ histories, 200 regions):

| $n$           | **0**       | **1**       | **2**       | **3**       | **4**       | **5**       | **8**        | **10**       |
|--------|--------|--------|--------|--------|--------|--------|--------|--------|
| MC $T_{n}$    | 0.13477(34) | 0.05546(23) | 0.04400(21) | 0.03364(18) | 0.02480(16) | 0.01822(13) | 0.006732(82) | 0.003346(58) |
| CP recurrence | 0.135335    | 0.055362    | 0.043786    | 0.033470    | 0.024916    | 0.018209    | 0.006697     | 0.003362     |

The two families agree term by term. ($T_{0} = e^{- 2}$ exactly in the deterministic column.) The sum of the CP terms through $n = 40$ is 0.356504, against the $S_{256}$ transmission 0.356501 of Chapter 6 — the Neumann series and the discrete-ordinates solution are the same answer.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId127.png
:alt: Left: transmission by collision order, Monte Carlo against the deterministic recurrence; right: partial sums converging to the total transmission.
:width: 80%
:align: center

Left: transmission by collision order, Monte Carlo against the deterministic recurrence; right: partial sums converging to the total transmission.
```
