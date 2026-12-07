#!/usr/bin/env python3
"""Special functions, Chapter 4, Exercise 5 -- partial-wave check  sum_l (2l+1) j_l(x)^2 = 1.

Follows from the plane-wave expansion e^{ikz} = sum_l i^l (2l+1) j_l(kr) P_l(cos theta) (DLMF 10.60).
The terms decay rapidly once l > x.   Run:  python3 ch4_ex5.py
"""
import numpy as np


def j_miller(L, x):
    """j_0..j_L(x) by downward recurrence (Miller), normalised with j_0 = sin x / x (or j_1)"""
    M = int(L + x + 20 + np.sqrt(40 * (L + x)))
    f = np.zeros(M + 2); f[M] = 1e-30
    for l in range(M, 0, -1):
        f[l - 1] = (2 * l + 1) / x * f[l] - f[l + 1]
        if abs(f[l - 1]) > 1e250:
            f[l - 1:] *= 1e-250
    j0 = np.sin(x) / x; j1 = np.sin(x) / x ** 2 - np.cos(x) / x
    scale = j0 / f[0] if abs(j0) > abs(j1) else j1 / f[1]
    return f[:L + 1] * scale


if __name__ == "__main__":
    for x in (5.0, 30.0):
        j = j_miller(80, x)
        partial = np.cumsum((2 * np.arange(81) + 1) * j ** 2)
        print(f"x = {x:g}:")
        for L in (int(x) - 2, int(x), int(x) + 5, int(x) + 10, int(x) + 15, int(x) + 20):
            print(f"   L = {L:3d}:  1 - sum = {1 - partial[L]: .1e}")
    print("The defect drops sharply once L exceeds x (the classical impact parameter l ~ kr).")
