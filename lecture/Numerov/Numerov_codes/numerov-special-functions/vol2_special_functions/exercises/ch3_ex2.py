#!/usr/bin/env python3
"""Special functions, Chapter 3, Exercise 2 -- the starting index of Miller's algorithm.

Miller: start at an even index M with f_{M+1} = 0, f_M = tiny, recur downwards
f_{n-1} = (2n/x) f_n - f_{n+1}, normalise with f_0 + 2(f_2 + f_4 + ...) = 1.
Find the smallest M that gives J_5(10) to 1e-13 and compare with the Numerical-Recipes rule
M = 2[(n + sqrt(40 n))/2], which is designed for x < n.   Run:  python3 ch3_ex2.py
"""
import numpy as np
from scipy.special import jv            # reference value


def J_miller(n, x, M):
    M += M % 2
    f = np.zeros(M + 2); f[M] = 1e-30
    for k in range(M, 0, -1):
        f[k - 1] = 2 * k / x * f[k] - f[k + 1]
        if abs(f[k - 1]) > 1e250:
            f[k - 1:] *= 1e-250
    return f[n] / (f[0] + 2 * f[2:M + 1:2].sum())


if __name__ == "__main__":
    n, x = 5, 10.0
    ref = jv(n, x)
    print(f"J_{n}({x:g}) = {ref:.16f}")
    Mmin = None
    for M in range(8, 52, 2):
        err = abs(J_miller(n, x, M) - ref) / abs(ref)
        flag = ""
        if Mmin is None and err < 1e-13:
            Mmin, flag = M, "   <- first M with rel. error < 1e-13"
        print(f"  M = {M:3d}:  rel. error {err:.1e}{flag}")
    nr = 2 * ((n + int(np.sqrt(40 * n))) // 2)
    print(f"Numerical-Recipes rule: M = {nr};  needed here: M = {Mmin}.")
    print("The NR rule assumes x < n; for x > n the start must lie well above x (M ~ x + sqrt(40 x) + ... ~ 30).")
