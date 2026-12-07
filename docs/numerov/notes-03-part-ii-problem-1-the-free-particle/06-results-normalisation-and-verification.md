# Results, normalisation and verification

**Part A — accuracy of the integration ($k=2$, $X=10$, i.e. about 3 wavelengths).**

| N | h | error (exact start) | ratio | error (Taylor start) | ratio |
|---:|---:|---:|---:|---:|---:|
| 25 | 0.400 | 1.55e-02 | — | 1.14e-01 | — |
| 50 | 0.200 | 1.01e-03 | 15.4 | 2.71e-02 | 4.2 |
| 100 | 0.100 | 6.29e-05 | 16.1 | 6.69e-03 | 4.1 |
| 200 | 0.050 | 3.92e-06 | 16.0 | 1.67e-03 | 4.0 |
| 400 | 0.025 | 2.46e-07 | 16.0 | 4.17e-04 | 4.0 |
| 800 | 0.0125 | 1.53e-08 | 16.0 | 1.04e-04 | 4.0 |
| 1600 | 0.00625 | 9.50e-10 | 16.1 | 2.60e-05 | 4.0 |
| 3200 | 0.00313 | 5.40e-11 | 17.6 | 6.51e-06 | 4.0 |

Fitted orders: $p = 4.01$ with the exact start, $p = 2.01$ with the Taylor start — exactly as predicted by the starting-value analysis of Part I (fault no. 2).

**Part B — box of length $L=1$, $N=200$ ($h=0.005$).**

| n | Eₙ Numerov | Eₙ exact | rel. error | ∫ψ²dx | max\|ψ − ψₑₓ\| |
|---:|---:|---:|---:|---:|---:|
| 1 | 4.934802199274 | 4.934802200545 | 2.6e-10 | 1.000000000000 | 1.6e-11 |
| 2 | 19.739208722038 | 19.739208802179 | 4.1e-09 | 1.000000000000 | 1.3e-11 |
| 3 | 44.413218892273 | 44.413219804902 | 2.1e-08 | 1.000000000000 | 5.4e-12 |
| 4 | 78.956830080506 | 78.956835208715 | 6.5e-08 | 1.000000000000 | 4.3e-12 |

The overlap matrix $\langle\psi_i|\psi_j\rangle$ equals the identity to within $5\times10^{-12}$: the numerical eigenfunctions are normalised and mutually orthogonal, as eigenfunctions of a Hermitian operator must be. The relative energy error grows like $n^4$ because the error constant contains $k^4 h^4$ — higher states have shorter wavelengths and are resolved by fewer points.

```{figure} /numerov/_img/python-p1_wavefunctions.png
:alt: Problem 1. (a) Numerov solution of the free particle compared with sin kx. (b) The first four normalised eigenfunctions in the box (dots) on top of the exact ones (grey).
:width: 100%
:align: center

Problem 1. (a) Numerov solution of the free particle compared with $\sin kx$. (b) The first four normalised eigenfunctions in the box (dots) on top of the exact ones (grey).
```
