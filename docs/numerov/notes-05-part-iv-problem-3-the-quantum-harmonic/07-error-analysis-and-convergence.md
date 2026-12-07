# Error analysis and convergence

Three error sources are separated.

**(a) Discretisation error** (vary $h$ at fixed $L = 7$):

| N | h | \|ΔE₀\| | ratio | \|ΔE₂\| | ratio | \|ΔE₄\| | ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 70 | 0.2 | 6.28e-06 | — | 1.58e-04 | — | 8.18e-04 | — |
| 140 | 0.1 | 3.91e-07 | 16.1 | 9.79e-06 | 16.1 | 5.06e-05 | 16.2 |
| 280 | 0.05 | 2.44e-08 | 16.0 | 6.11e-07 | 16.0 | 3.15e-06 | 16.0 |
| 560 | 0.025 | 1.53e-09 | 16.0 | 3.82e-08 | 16.0 | 1.97e-07 | 16.0 |
| 1120 | 0.0125 | 9.57e-11 | 15.9 | 2.38e-09 | 16.0 | 1.23e-08 | 16.0 |
| 2240 | 0.00625 | 6.20e-12 | 15.4 | 1.50e-10 | 15.9 | 7.69e-10 | 16.0 |
| 4480 | 0.003125 | 3.42e-12 | 1.8 | 1.16e-11 | 12.9 | 4.83e-11 | 15.9 |
| 8960 | 0.0015625 | 6.02e-12 | 0.6 | 6.95e-12 | 1.7 | 5.45e-12 | 8.9 |

The ratio 16 (order $p = 4.00$ for all three states) holds over five halvings; then the round-off floor ($\sim 5\times10^{-12}$) is reached.

**(b) Truncation (box-size) error** (vary $L$ at fixed $h = 0.005$): replacing $\psi(\pm\infty)=0$ by $\psi(\pm L)=0$ raises the energy by an amount proportional to $|\psi_n(L)|^2 \sim e^{-L^2}$.

| L | \|ΔE₀\| | \|ΔE₂\| | \|ΔE₄\| |
|---:|---:|---:|---:|
| 3.0 | 3.9e-04 | 4.1e-02 | 4.5e-01 |
| 4.0 | 4.9e-07 | 2.0e-04 | 9.6e-03 |
| 5.0 | 7.5e-11 | 8.4e-08 | 1.3e-05 |
| 6.0 | 1.9e-12 | 5.6e-11 | 9.7e-10 |
| 7.0 | 2.7e-12 | 6.2e-11 | 3.2e-10 |

Higher states extend further ($x_t = \sqrt{2n+1}$) and need a larger box. Rule: choose $L$ a few units beyond the outermost turning point of the highest state required. Beyond $L\approx 6$ the remaining error is the discretisation error of panel (a).

**(c) Round-off error** — visible as the floor in panel (a).

**Richardson extrapolation** for $E_4$: $E(h=0.1) = 4.4999494339$, $E(h=0.05) = 4.4999968479$, giving $E_R = 4.5000000088$ (error $9\times10^{-9}$ instead of $3\times10^{-6}$).

```{figure} /numerov/_img/python-p3_convergence.png
:alt: Problem 3, convergence. (a) Error of E0, E2, E4 versus step: slope 4 down to the round-off floor. (b) Error versus box half-width: the Gaussian decay of the boundary error.
:width: 100%
:align: center

Problem 3, convergence. (a) Error of $E_0, E_2, E_4$ versus step: slope 4 down to the round-off floor. (b) Error versus box half-width: the Gaussian decay of the boundary error.
```
