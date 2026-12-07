#!/usr/bin/env python3
"""Special functions, Chapter 4, Exercise 2 -- where the upward recurrence for j_l fails.

f_{l+1} = (2l+1)/x f_l - f_{l-1} is satisfied by j_l (minimal for l > x) and y_l (dominant).  Round-off
of size u (unit round-off) excites y_l, so the relative error of upward j_l grows like u |y_l/j_l|.
Run:  python3 ch4_ex2.py
"""
import numpy as np
from scipy.special import spherical_jn, spherical_yn

EPS = np.finfo(float).eps / 2          # unit round-off u = 1.1e-16


def j_up(L, x):
    j = np.zeros(L + 1)
    j[0] = np.sin(x) / x
    j[1] = np.sin(x) / x ** 2 - np.cos(x) / x
    for l in range(1, L):
        j[l + 1] = (2 * l + 1) / x * j[l] - j[l - 1]
    return j


if __name__ == "__main__":
    print(f"{'x':>5} {'l':>3} {'rel.err upward':>15} {'u |y_l/j_l|':>14}")
    for x in (2.0, 10.0):
        J = j_up(30, x)
        for l in (2, 5, 10, 15, 20):
            ref = spherical_jn(l, x)
            pred = EPS * abs(spherical_yn(l, x) / ref)
            print(f"{x:5.1f} {l:3d} {abs(J[l] - ref) / abs(ref):15.1e} {pred:14.1e}")
    print("Upward recurrence is accurate while l < x and fails as soon as l exceeds x;")
    print("the error tracks u |y_l/j_l| within a factor of a few (l = 10, x = 2: |y/j| = 5e12).")
