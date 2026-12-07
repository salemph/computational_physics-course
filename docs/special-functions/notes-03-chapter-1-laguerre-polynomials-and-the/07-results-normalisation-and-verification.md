# 1.7 Results, normalisation and verification

**Part A.** $L_{30}^{(1)}(x)$ against a 50-digit reference (mpmath [5]):

| x | recurrence | rel. error recurrence | rel. error explicit sum |
|---:|---:|---:|---:|
| 0.5 | 2.163585262160450 | 1.2e-15 | 1.9e-12 |
| 5 | −4.516468178217739 | 5.9e-16 | 2.7e-07 |
| 20 | −1624.339169078655 | 1.4e-16 | 6.9e-02 |
| 60 | 4.650827778222133e+11 | 2.6e-16 | 2.3e-01 |

Further checks: the 20-point Gauss–Laguerre nodes from Newton and from Golub–Welsch agree to $3.6\times10^{-14}$, $\sum w_i = 1$ to $10^{-14}$; orthogonality of $L_0^{(2)}\dots L_{12}^{(2)}$ with a 40-point rule holds to $2.8\times10^{-14}$; agreement with SciPy [4] `eval_genlaguerre` to $1.4\times10^{-14}$. A 20-point rule integrates $x^{39}e^{-x}$ exactly ($4\times10^{-16}$) but not $x^{40}e^{-x}$ ($7\times10^{-12}$), as the theory of Gaussian quadrature predicts [2, §3.5(v)].

**Part B.** Hydrogen, $h = 0.01$, Frobenius start:

| n | l | E Numerov | E exact | \|ΔE\| | ∫u²dr | max\|u − u_ex\| | ⟨r⟩ | ⟨r⟩ exact | ⟨V⟩/2E |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0 | −0.500000000093 | −0.5 | 9.3e-11 | 1.000000000000 | 9.4e-10 | 1.50000 | 1.5 | 1.0000000 |
| 2 | 0 | −0.125000000001 | −0.125 | 1.4e-12 | 1.000000000000 | 7.1e-11 | 6.00000 | 6 | 1.0000000 |
| 2 | 1 | −0.124999999999 | −0.125 | 1.5e-12 | 1.000000000000 | 8.2e-12 | 5.00000 | 5 | 1.0000000 |
| 3 | 0 | −0.055555555556 | −1/18 | 1.9e-13 | 1.000000000000 | 1.6e-11 | 13.50000 | 13.5 | 1.0000000 |
| 3 | 1 | −0.055555555555 | −1/18 | 5.2e-13 | 1.000000000000 | 8.3e-12 | 12.50000 | 12.5 | 1.0000000 |
| 3 | 2 | −0.055555555556 | −1/18 | 1.8e-13 | 1.000000000000 | 1.6e-12 | 10.50000 | 10.5 | 1.0000000 |
| 4 | 3 | −0.031250000000 | −1/32 | 1.0e-13 | 1.000000000000 | 3.1e-12 | 18.00000 | 18 | 1.0000000 |

The energy scan finds, for each $l$, exactly the levels $n = l+1, l+2,\dots$ — the **$l$-degeneracy** of the Coulomb problem [27, §36] is reproduced. States of equal $l$ are orthogonal (below $10^{-9}$), and the virial theorem holds to 7 digits.

```{figure} /special-functions/_img/python-ch1_hydrogen.png
:alt: (a) Radial probability densities unl^2 (lines: Numerov; dots: exact functions built from the Laguerre recurrence). (b) Pointwise error at h = 0.01.
:width: 100%
:align: center

(a) Radial probability densities $u_{nl}^2$ (lines: Numerov; dots: exact functions built from the Laguerre recurrence). (b) Pointwise error at $h = 0.01$.
```
