# Summary

|  | **Laguerre / hydrogen** | **Legendre / angular** | **Bessel** $`J_{m}`$ **/ circular well** | **spherical Bessel / spherical well** |
|----|----|----|----|----|
| Stable way to compute the function | forward recurrence | forward (normalised) recurrence | Miller (backward) | Miller for $`j_{l}`$, forward for $`y_{l}`$ |
| What fails | explicit sum (cancellation) | explicit sum; unnormalised overflow | power series; forward recurrence $`n > x`$ | upward $`j_{l}`$; closed forms at small $`x`$ |
| Gauss rule / zeros | Gauss–Laguerre (Newton, Golub–Welsch) | Gauss–Legendre | McMahon + Newton | scan + Newton |
| Liouville variable | $`u = rR`$ (analytic) | $`u = \sqrt{\sin\theta}\,\Theta`$ (not analytic) | $`u = \sqrt{r}R`$ (not analytic) | $`u = rR`$ (analytic) |
| Shooting | two-sided, turning point | two-sided, both poles | outward, $`u(1) = 0`$ | outward, $`u(1) = 0`$ |
| Start fault | naive start: order 2 (s), 3 (p) | first nodes: order $`\min(4,2m)`$, none for $`m = 0`$ | first nodes: order $`\min(4,2m)`$ | naive start: order 3 for $`l = 1`$ |
| Cure | Frobenius series | Frobenius up to fixed $`\theta_{s}`$ | Frobenius up to fixed $`r_{s}`$ | Frobenius values |
| Accuracy reached | 
$$
10^{- 13}
$$ | 
$$
10^{- 11}
$$ | 
$$
10^{- 11}
$$ | 
$$
10^{- 11}
$$ |

Key messages:

1.  **Recurrences are the method of choice — in the stable direction.** Dominant solutions forwards, minimal solutions backwards (Miller). Explicit sums and closed forms are for small arguments only.
2.  **Always verify with an identity that does not use the code being tested**: Jacobi–Anger, cross products, sums of weights, orthogonality, virial theorem.
3.  **Separation of variables gives singular ODEs.** Numerov keeps its fourth order only if the solution is smooth on the integration interval: start from a Frobenius series at a fixed point, never at the first grid nodes of a non-analytic solution.
4.  **A calculation can converge perfectly in** $`h`$ **and still be wrong** (angular equation, $`m = 0`$: error $`1.7 \times 10^{- 2}`$ for every $`h`$). Convergence studies are necessary, not sufficient; comparison with an exact limit is indispensable.
5.  Richardson extrapolation and Gauss quadrature are cheap ways to gain digits — provided the error model ($`h^{4}`$, analyticity) actually holds.
