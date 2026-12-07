# 3.7 Results, normalisation and verification

**Part A.**

| n | x | Miller | rel. error Miller | rel. error series |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0.7651976865579666 | 0 | 0 |
| 5 | 10 | −0.2340615281867937 | 3.6e-16 | 3.9e-14 |
| 0 | 30 | −0.08636798358104024 | 3.2e-16 | 1.4e-04 |
| 3 | 50 | 0.09273480406163438 | 6.0e-16 | 2.9e+04 |
| 20 | 5 | 2.770330052128941e-11 | 3.5e-16 | 2.3e-16 |
| 50 | 1 | 2.906004948173239e-80 | 1.3e-16 | 1.3e-16 |

Forward recurrence at $x = 1$ (started from exact $J_0, J_1$): relative error $1.9\times10^{-11}$ at $n=5$, $8.2$ at $n=10$, $10^{64}$ at $n=30$; Miller stays at $4\times10^{-16}$. Independent checks: Jacobi–Anger identity satisfied to $4\times10^{-16}$ for $x = 0.5, 7.3, 25$; agreement with SciPy [4] `jv` ($5\times10^{-16}$) and with the Fortran intrinsic `bessel_jn` [7] ($3\times10^{-16}$, $n\le10$, $0.1\le x\le40$). Zeros $j_{n,s}$ ($n\le3$, $s\le5$) agree with mpmath [5] to $\le 2\times10^{-15}$; e.g. $j_{0,1} = 2.404825557696$, $j_{1,1} = 3.831705970208$.

**Part B** ($N = 400$, $r_s = 1/8$):

| m | s | E Numerov | j²/2 (Part A) | \|ΔE\| | ∫u²dr | max\|u − u_ex\| | ⟨r²⟩ | exact |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 2.891592973150 | 2.891592981473 | 8.3e-09 | 1.000000000000 | 1.7e-09 | 0.218057 | 0.218057 |
| 0 | 2 | 15.235631154365 | 15.235631171831 | 1.7e-08 | 1.000000000000 | 2.2e-09 | 0.311455 | 0.311455 |
| 0 | 3 | 37.443503350309 | 37.443503395348 | 4.5e-08 | 1.000000000000 | 1.9e-09 | 0.324431 | 0.324431 |
| 1 | 1 | 7.340985321312 | 7.340985321062 | 2.5e-10 | 1.000000000000 | 1.2e-10 | 0.333333 | 0.333333 |
| 1 | 2 | 24.609228154294 | 24.609228160847 | 6.6e-09 | 1.000000000000 | 4.3e-10 | 0.333333 | 0.333333 |
| 2 | 1 | 13.187308212838 | 13.187308213582 | 7.4e-10 | 1.000000000000 | 4.9e-11 | 0.409164 | 0.409164 |
| 3 | 1 | 20.353232907800 | 20.353232909100 | 1.3e-09 | 1.000000000000 | 1.8e-10 | 0.464353 | 0.464353 |

Orthogonality of the $m=0$ states: $7.5\times10^{-10}$. (Note $\langle r^2\rangle = 1/3$ exactly for every $m=1$ state — a nice check of the formula.)

```{figure} /special-functions/_img/python-ch3_well.png
:alt: (a) Radial functions R(r) (lines) and the exact sqrt2 Jm(jr)/|Jm+1(j)| (dots). (b) Probability density of the real standing wave J1(j1,2r)cosphi.
:width: 100%
:align: center

(a) Radial functions $R(r)$ (lines) and the exact $\sqrt2 J_m(jr)/|J_{m+1}(j)|$ (dots). (b) Probability density of the real standing wave $J_1(j_{1,2}r)\cos\phi$.
```
