#!/usr/bin/env python3
"""Special functions, Chapter 4, Exercise 4 -- the shell model of the spherical infinite well.

Levels E = z_{l,s}^2/2 (z_{l,s} = s-th zero of j_l), each 2(2l+1)-fold degenerate (spin included).
Order the levels and add up the occupancies: 2, 8, 20 are nuclear magic numbers; 28, 50, 82, 126 need the
spin-orbit splitting.   Run:  python3 ch4_ex4.py
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import spherical_jn

SPD = "spdfghiklm"


def jl_zeros(l, S):
    """first S zeros of j_l: scan with step 0.1, then refine"""
    z, x = [], max(l, 1) * 0.5
    while len(z) < S:
        a, b = x, x + 0.1
        if np.sign(spherical_jn(l, a)) != np.sign(spherical_jn(l, b)):
            z.append(brentq(lambda t: spherical_jn(l, t), a, b, xtol=1e-14))
        x = b
    return z


if __name__ == "__main__":
    lev = sorted((z, l, s) for l in range(8) for s, z in enumerate(jl_zeros(l, 4), 1))
    total = 0
    print(f"{'level':>6} {'z_ls':>8} {'2(2l+1)':>8} {'cumulative':>11}")
    for z, l, s in lev[:12]:
        g = 2 * (2 * l + 1); total += g
        print(f"{str(s) + SPD[l]:>6} {z:8.3f} {g:8d} {total:11d}")
    print("Occupancies 2, 8, 18, 20, 34, 40, 58, 68, 90, 92: the magic numbers 2, 8, 20 appear as shell closures.")
