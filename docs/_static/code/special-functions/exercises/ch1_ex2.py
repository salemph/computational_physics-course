#!/usr/bin/env python3
"""Special functions, Chapter 1, Exercise 2 -- cancellation in the explicit sum of L_30^(1)(x).

The terms of L_n^(a)(x) = sum_k (-1)^k C(n+a, n-k) x^k/k! alternate in sign; the largest term T_max
is far larger than the result, so the relative error is about eps * T_max / |L|.
Run:  python3 ch1_ex2.py   (mpmath gives the 50-digit reference)
"""
from math import exp, lgamma, factorial
import numpy as np
import mpmath as mp

mp.mp.dps = 50
EPS = np.finfo(float).eps


def terms(n, a, x):
    return [(-1) ** k * exp(lgamma(n + a + 1) - lgamma(n - k + 1) - lgamma(a + k + 1)) * x ** k / factorial(k)
            for k in range(n + 1)]


def recurrence(n, a, x):
    L0, L1 = 1.0, 1.0 + a - x
    for k in range(1, n):
        L0, L1 = L1, ((2 * k + 1 + a - x) * L1 - (k + a) * L0) / (k + 1)
    return L1


if __name__ == "__main__":
    n, a = 30, 1
    print(f"{'x':>5} {'largest term':>13} {'at k':>5} {'|L| (mpmath)':>14} {'eps*T/|L|':>10} "
          f"{'sum: rel.err':>13} {'recurrence':>11}")
    for x in (1.0, 5.0, 15.0, 30.0, 45.0, 60.0):
        t = terms(n, a, x)
        kmax = int(np.argmax(np.abs(t)))
        ref = float(mp.laguerre(n, a, x))
        s = sum(t)
        print(f"{x:5.0f} {abs(t[kmax]):13.3e} {kmax:5d} {abs(ref):14.3e} {EPS * abs(t[kmax]) / abs(ref):10.1e} "
              f"{abs(s - ref) / abs(ref):13.1e} {abs(recurrence(n, a, x) - ref) / abs(ref):11.1e}")
    print("The error is far above eps*T_max/|L| because each term is itself computed through exp(lgamma(...)),")
    print("with a relative error ~ |log term| * eps ~ 50 eps; at x = 60, T_max ~ 1e25 (k = 22) against |L| ~ 4.7e11")
    print("gives an error of order 1e-1.  The recurrence stays at round-off level for every x.")
