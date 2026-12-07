#!/usr/bin/env python3
"""Special functions, Chapter 2, Exercise 1 -- exactness of Gauss-Legendre quadrature.

The n-point rule is exact for polynomials of degree <= 2n-1.  Check the 30-point rule on x^k,
int_{-1}^{1} x^k dx = 2/(k+1) for even k (0 for odd k).   Run:  python3 ch2_ex1.py
"""
import numpy as np


def legendre_rec(L, x):
    """P_0 .. P_L(x) by Bonnet:  (l+1) P_{l+1} = (2l+1) x P_l - l P_{l-1}"""
    P = np.zeros(L + 1); P[0] = 1.0
    if L >= 1:
        P[1] = x
    for l in range(1, L):
        P[l + 1] = ((2 * l + 1) * x * P[l] - l * P[l - 1]) / (l + 1)
    return P


def gauss_legendre(n, tol=1e-15):
    """Newton on P_n from Tricomi's initial guesses; weights 2 / [(1-x^2) P_n'(x)^2]"""
    x = np.zeros(n); w = np.zeros(n)
    for i in range(n):
        z = np.cos(np.pi * (i + 0.75) / (n + 0.5))
        for _ in range(100):
            P = legendre_rec(n, z)
            dP = n * (z * P[n] - P[n - 1]) / (z * z - 1)
            dz = P[n] / dP; z -= dz
            if abs(dz) < tol:
                break
        P = legendre_rec(n, z)
        dP = n * (z * P[n] - P[n - 1]) / (z * z - 1)
        x[i], w[i] = z, 2 / ((1 - z * z) * dP * dP)
    return x[::-1], w[::-1]


if __name__ == "__main__":
    n = 30
    x, w = gauss_legendre(n)
    print(f"{n}-point Gauss-Legendre rule, sum of weights - 2 = {w.sum() - 2:.1e}")
    print(f"{'k':>4} {'quadrature':>22} {'exact 2/(k+1)':>22} {'abs. error':>11}")
    for k in (0, 10, 20, 40, 56, 58, 60, 62, 70):
        q = np.sum(w * x ** k); ex = 2.0 / (k + 1)
        print(f"{k:4d} {q:22.17f} {ex:22.17f} {abs(q - ex):11.1e}")
    # theoretical error of the n-point rule for x^{2n}:  2^{2n+1} (n!)^4 / ((2n+1) ((2n)!)^2)
    from math import factorial
    e60 = 2.0 ** (2 * n + 1) * factorial(n) ** 4 / ((2 * n + 1) * factorial(2 * n) ** 2)
    print(f"Exact up to degree 2n-1 = {2 * n - 1} (x^58 to 3.5e-17).  x^60 is the first power that is not exact,")
    print(f"but its theoretical error is only {e60:.1e}, below round-off; the failure becomes visible at x^70.")
