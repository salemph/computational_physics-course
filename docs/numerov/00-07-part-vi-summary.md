# Part VI — Summary

|  | **Free particle** | **Square barrier** | **Harmonic oscillator** |
|----|----|----|----|
| Spectrum | continuous (discrete in a box) | continuous | discrete |
| Numerov use | initial value / shooting to $`\psi(L) = 0`$ | backward complex integration | two-sided shooting + matching |
| Normalisation | Simpson (box); none possible on $`\mathbb{R}`$ | incident amplitude, flux $`R + T = 1`$ | Simpson |
| Main fault met | starting values | discontinuous $`V`$ | instability in forbidden region |
| Observed order | 4 (2 with Taylor start) | 2 naive, 4 corrected | 4 |
| Best accuracy reached | 
$$
\sim 10^{- 11}
$$ | 
$$
\sim 10^{- 12}
$$ | 
$$
\sim 10^{- 12}
$$ |

Key messages:

1.  Numerov is a cheap fourth-order integrator for $`\psi'' = - k^{2}\psi`$; the observed ratio 16 on halving $`h`$ is the signature of correct implementation.
2.  The order is only realised if the starting values are accurate enough, the potential is smooth (or its discontinuities are treated explicitly) and integration never proceeds into a classically forbidden region.
3.  Normalisation, orthogonality, the virial theorem and current conservation are necessary checks — but only comparison with exact results or grid refinement measures the *error*.
4.  Grid refinement cannot go below the round-off floor; Richardson extrapolation is the cheap way to gain extra digits.
