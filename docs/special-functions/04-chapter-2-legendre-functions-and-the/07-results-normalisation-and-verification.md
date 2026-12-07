# 2.7 Results, normalisation and verification

**Part A.**

| l | x | Bonnet recurrence | rel. error recurrence | rel. error explicit sum |
|---:|---:|---:|---:|---:|
| 10 | 0.30 | 0.2514763495160157 | 2.2e-16 | 4.4e-16 |
| 40 | 0.30 | 0.1251158458557079 | 2.2e-16 | 3.0e-12 |
| 60 | 0.05 | −0.1019617243819477 | 0 | 8.2e-16 |
| 100 | 0.90 | 0.1022658205587189 | 4.1e-16 | 6.7e+17 |

For $l=100$, $x=0.9$ the explicit sum returns a number of order $10^{17}$ instead of $0.10$. The normalised recurrence gives $\bar P_{200}^{180}(0.5) = 0.07231608361615147$ (relative error $1.1\times10^{-14}$) where the unnormalised one overflows. Orthonormality of $\bar P_3^3\dots\bar P_{20}^3$ with a 30-point rule: $7\times10^{-16}$; agreement with SciPy [4] `lpmv`: $4\times10^{-15}$.

**Part B** ($N = 400$, $\theta_s = 0.4$). A scan of $D(\lambda)$ for $m=1$ finds sign changes near 2.02, 5.97, 11.98, 19.98, 29.98, 41.98 — exactly $l(l+1)$ for $l = 1\dots6$ and no spurious root.

| l | m | λ Numerov | l(l+1) | \|Δλ\| | ∫u²dθ | max\|u − u_ex\| | ⟨cos²θ⟩ | exact |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | −0.000000002115 | 0 | 2.1e-09 | 1.000000000000 | 7.8e-09 | 0.3333333 | 0.3333333 |
| 1 | 0 | 1.999999994594 | 2 | 5.4e-09 | 1.000000000000 | 1.4e-08 | 0.6000000 | 0.6000000 |
| 2 | 0 | 5.999999991221 | 6 | 8.8e-09 | 1.000000000000 | 1.7e-08 | 0.5238095 | 0.5238095 |
| 1 | 1 | 2.000000000168 | 2 | 1.7e-10 | 1.000000000000 | 1.2e-10 | 0.2000000 | 0.2000000 |
| 2 | 1 | 5.999999998116 | 6 | 1.9e-09 | 1.000000000000 | 4.5e-10 | 0.4285714 | 0.4285714 |
| 3 | 1 | 11.999999979338 | 12 | 2.1e-08 | 1.000000000000 | 1.2e-09 | 0.4666667 | 0.4666667 |
| 2 | 2 | 5.999999999185 | 6 | 8.1e-10 | 1.000000000000 | 5.6e-11 | 0.1428571 | 0.1428571 |
| 3 | 2 | 11.999999989533 | 12 | 1.0e-08 | 1.000000000000 | 4.0e-10 | 0.3333333 | 0.3333333 |
| 5 | 3 | 29.999999892684 | 30 | 1.1e-07 | 1.000000000000 | 4.7e-09 | 0.3504273 | 0.3504274 |

Orthogonality for $m=1$: $7\times10^{-10}$; parity $(-1)^{l+m}$ satisfied to $8\times10^{-12}$.

```{figure} /special-functions/_img/python-ch2_rotor.png
:alt: (a) Numerov solutions u(theta) and the exact sqrtsintheta,bar Pl^m(costheta). (b) Polar diagrams of |bar Pl^m(costheta)|^2 (the familiar orbital shapes).
:width: 100%
:align: center

(a) Numerov solutions $u(\theta)$ and the exact $\sqrt{\sin\theta}\,\bar P_l^m(\cos\theta)$. (b) Polar diagrams of $|\bar P_l^m(\cos\theta)|^2$ (the familiar orbital shapes).
```
