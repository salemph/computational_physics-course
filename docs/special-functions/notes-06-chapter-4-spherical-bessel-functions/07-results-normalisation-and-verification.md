# 4.7 Results, normalisation and verification

**Part A.**

| l | x | j_l (Miller) | rel. error Miller | rel. error upward recurrence |
|---:|---:|---:|---:|---:|
| 2 | 5 | 0.1347312100851252 | 0 | 0 |
| 5 | 1 | 9.256115861125814e-05 | 1.5e-16 | 4.4e-10 |
| 10 | 2 | 6.825300864974727e-08 | 1.9e-16 | 1.8e-04 |
| 20 | 30 | −0.01471159335342906 | 2.1e-15 | 5.9e-16 |
| 30 | 1 | 5.566831266981347e-43 | 1.4e-16 | 2.2e+66 |
| 3 | 10⁻⁴ | 9.523809518518520e-15 | 0 | 3.5e+11 |

$y_l$ by upward recurrence is accurate to $3\times10^{-16}$ even for $y_{30}(1)\approx-2.9\times10^{40}$. The cross product $x^2(j_ly_{l-1}-j_{l-1}y_l) = 1$ holds to $7\times10^{-16}$ for $l\le25$ and $x = 0.5, 3, 20$ — an independent check that needs no reference software. Agreement with SciPy [4] `spherical_jn`: $1.4\times10^{-15}$. Zeros (e.g. $z_{1,1} = 4.493409457909$, $z_{2,1} = 5.763459196895$) agree with mpmath [5] to $\le2\times10^{-15}$.

**Part B** ($N = 400$, Frobenius start):

| l | s | E Numerov | z²/2 (Part A) | \|ΔE\| | ∫u²dr | max\|u − u_ex\| | ⟨r²⟩ | exact |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 4.934802200474 | 4.934802200545 | 7.1e-11 | 1.000000000000 | 5.2e-11 | 0.282673 | 0.282673 |
| 0 | 2 | 19.739208797098 | 19.739208802179 | 5.1e-09 | 1.000000000000 | 7.6e-12 | 0.320668 | 0.320668 |
| 1 | 1 | 10.095364277786 | 10.095364278213 | 4.3e-10 | 1.000000000000 | 2.3e-11 | 0.374606 | 0.374606 |
| 1 | 2 | 29.839757959217 | 29.839757972055 | 1.3e-08 | 1.000000000000 | 3.0e-10 | 0.347297 | 0.347297 |
| 2 | 1 | 16.608730956157 | 16.608730957134 | 9.8e-10 | 1.000000000000 | 1.1e-10 | 0.438700 | 0.438700 |
| 3 | 1 | 24.415596820069 | 24.415596821810 | 1.7e-09 | 1.000000000000 | 2.5e-10 | 0.486924 | 0.486924 |

(The exact $\langle r^2\rangle$ was obtained by 50-digit quadrature of $j_l^2$.) Orthogonality between states of equal $l$: $1.5\times10^{-11}$.

```{figure} /special-functions/_img/python-ch4_well.png
:alt: (a) Numerov u(r) (lines) vs sqrt2,r,jl(zr)/|jl+1(z)| (dots). (b) Level scheme of the spherical well — the ordering behind the nuclear shell model.
:width: 100%
:align: center

(a) Numerov $u(r)$ (lines) vs $\sqrt2\,r\,j_l(zr)/|j_{l+1}(z)|$ (dots). (b) Level scheme of the spherical well — the ordering behind the nuclear shell model.
```
