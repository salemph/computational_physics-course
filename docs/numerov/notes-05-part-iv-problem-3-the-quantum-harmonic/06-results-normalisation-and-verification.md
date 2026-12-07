# Results, normalisation and verification

Box $[-7, 7]$, $N = 1400$ ($h = 0.01$):

| n | Eₙ Numerov | exact | \|ΔE\| | ∫ψ²dx | max\|ψ − ψₑₓ\| | ⟨V⟩ | Eₙ/2 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.499999999961 | 0.5 | 3.9e-11 | 1.000000000000 | 7.1e-11 | 0.250000 | 0.2500 |
| 1 | 1.499999999727 | 1.5 | 2.7e-10 | 1.000000000000 | 2.4e-10 | 0.750000 | 0.7500 |
| 2 | 2.499999999023 | 2.5 | 9.8e-10 | 1.000000000000 | 1.2e-09 | 1.250000 | 1.2500 |
| 3 | 3.499999997539 | 3.5 | 2.5e-09 | 1.000000000000 | 6.6e-09 | 1.750000 | 1.7500 |
| 4 | 4.499999994962 | 4.5 | 5.0e-09 | 1.000000000000 | 3.2e-08 | 2.250000 | 2.2500 |
| 5 | 5.499999990976 | 5.5 | 9.0e-09 | 1.000000000000 | 1.3e-07 | 2.750000 | 2.7500 |

All checks pass: the energies agree with $n+\tfrac12$ to 8–10 digits, every state is normalised, the largest deviation of the overlap matrix from the identity is $3\times10^{-13}$, each state has the right number of nodes, and the virial theorem $\langle V\rangle = E_n/2$ is satisfied to six printed digits.

```{figure} /numerov/_img/python-p3_wavefunctions.png
:alt: Problem 3. (a) The normalised numerical eigenfunctions (lines) and the exact Hermite functions (dots), drawn at the height of their energy inside the potential. (b) Pointwise error
:width: 100%
:align: center

Problem 3. (a) The normalised numerical eigenfunctions (lines) and the exact Hermite functions (dots), drawn at the height of their energy inside the potential. (b) Pointwise error; it is largest for the highest state and in the classically forbidden tails.
```
