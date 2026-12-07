# 1.4 (d) Codes — Python 3 and Fortran 90

Four programs, each in both languages (full listings in Appendix C):

| **Program**              | **Purpose**                                       | **Key routines**                                                                         |
|------------------------|------------------------|------------------------|
| `rng.py` / `rng_mod.f90` | 48-bit LCG $x_{n + 1} = 5^{19}x_{n} \bmod 2^{48}$ | `next()` / `rng()`: product split into 24-bit halves so every intermediate is $< 2^{49}$ |
| `mc_keff`                | analog $k$-eigenvalue, slab/sphere                | `iso_dir`, `bin_of`, generation loop, bank resampling                                    |
| `mc_fixed`               | beam transmission, analog / implicit capture      | history loop, Russian roulette                                                           |
| `vmc_h`                  | VMC hydrogen                                      | Metropolis step, local energy, blocking                                                  |

**The portable generator.** The multiplicative generator with $g = 5^{19}$ and modulus $2^{48}$ is the classical MCNP generator. A direct product $g\, x_{n}$ overflows 64-bit integers, so both codes write $x = x_{h}2^{24} + x_{l}$ and $g = g_{h}2^{24} + g_{l}$ and use

$$g\, x \bmod 2^{48} = \left\lbrack x_{l}g_{l} + 2^{24}\left( \left( x_{h}g_{l} + x_{l}g_{h} \right) \bmod 2^{24} \right) \right\rbrack \bmod 2^{48}, \tag{1.9}$$

in which every product is below $2^{48}$. The Fortran kernel is

```fortran
function rng() result(xi)
  real(dp) :: xi
  integer(i8) :: x_hi, x_lo, mid
  x_hi = state / M24 ;  x_lo = mod(state, M24)
  mid   = mod(x_hi*G_LO + x_lo*G_HI, M24)
  state = mod(x_lo*G_LO + mid*M24, M48)
  xi = real(state, dp) / real(M48, dp)
end function rng
```

**The collision kernel** (Python; the Fortran is line-for-line identical):

```python
while True:
    s = -math.log(r.next()) / SIG_T              # free flight, Eq. (1.3)
    db = distance_to_boundary(p, u)
    if s >= db:
        break                                     # leakage
    p = [p[i] + s * u[i] for i in range(len(p))]
    k_sum += nu * SIG_F / SIG_T                   # collision estimator, Eq. (1.6)
    xi = r.next()
    if xi < p_s:   u = iso_dir()                  # scatter
    elif xi < p_f:                                # fission
        for _ in range(int(nu / k_prev + r.next())):
            new_bank.append(tuple(p))
        break
    else:          break                          # capture
```

**Cross-check.** Because the two implementations consume random numbers in the same order, they produce the same histories. For Ua-1-0-SP with $N = 2000$, 20 inactive and 100 active generations both give $k = 1.001011$; for the 1000-history, 50-generation test both print $k = 1.003428 \pm 0.003874$ and identical flux shapes; mc_fixed and vmc_h agree to every printed digit as well. This *bitwise* agreement is a far stronger test than agreement “within statistics”: any discrepancy in logic shows up as a different number.

**Build and run.**

```bash
gfortran -O2 -ffp-contract=off rng_mod.f90 mc_keff.f90 -o mc_keff
./mc_keff sphere 7.428998 Ua 20000 100 500       # python3 mc_keff.py ... same arguments
```

(`-ffp-contract=off` forbids fused multiply–add contractions, which would change rounding and break the bitwise agreement.)

## Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

```{runcode} python
:file: mc/code/mc/mc_keff.py
```

```{runcode} fortran
:file: mc/code/mc/mc_keff.f90
```

```{runcode} python
:file: mc/code/mc/mc_fixed.py
```

```{runcode} fortran
:file: mc/code/mc/mc_fixed.f90
```

```{runcode} python
:file: mc/code/mc/vmc_h.py
```

```{runcode} fortran
:file: mc/code/mc/vmc_h.f90
```
