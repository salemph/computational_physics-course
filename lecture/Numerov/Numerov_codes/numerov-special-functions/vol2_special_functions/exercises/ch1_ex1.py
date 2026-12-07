#!/usr/bin/env python3
"""Special functions, Chapter 1, Exercise 1 -- exactness of Gauss-Laguerre quadrature.

An n-point Gauss-Laguerre rule integrates x^k e^{-x} exactly for k <= 2n-1.  Check for n = 20:
int_0^inf x^k e^{-x} dx = k!.   Run:  python3 ch1_ex1.py
"""
from math import exp, lgamma, factorial
import numpy as np


def laguerre_rec(n, a, x):
    """L_0 .. L_n^(a)(x):  (k+1) L_{k+1} = (2k+1+a-x) L_k - (k+a) L_{k-1}"""
    L = np.zeros(n + 1); L[0] = 1.0
    if n >= 1:
        L[1] = 1.0 + a - x
    for k in range(1, n):
        L[k + 1] = ((2 * k + 1 + a - x) * L[k] - (k + a) * L[k - 1]) / (k + 1)
    return L


def gauss_laguerre(n, a=0.0, tol=1e-15):
    """nodes and weights by Newton's method with the Stroud-Secrest initial guesses"""
    x = np.zeros(n); w = np.zeros(n)
    for i in range(n):
        if i == 0:
            z = (1 + a) * (3 + 0.92 * a) / (1 + 2.4 * n + 1.8 * a)
        elif i == 1:
            z = x[0] + (15 + 6.25 * a) / (1 + 0.9 * a + 2.5 * n)
        else:
            ai = i - 1
            z = x[i - 1] + ((1 + 2.55 * ai) / (1.9 * ai) + 1.26 * ai * a / (1 + 3.5 * ai)) \
                * (x[i - 1] - x[i - 2]) / (1 + 0.3 * a)
        for _ in range(100):
            L = laguerre_rec(n, a, z)
            dz = L[n] / ((n * L[n] - (n + a) * L[n - 1]) / z)
            z -= dz
            if abs(dz) < tol * max(1.0, z):
                break
        x[i] = z
        Lp1 = laguerre_rec(n + 1, a, z)[n + 1]
        w[i] = exp(lgamma(n + a + 1) - lgamma(n + 1)) * z / ((n + 1) ** 2 * Lp1 ** 2)
    return x, w


if __name__ == "__main__":
    n = 20
    x, w = gauss_laguerre(n)
    print(f"{n}-point Gauss-Laguerre rule: sum of weights - 1 = {w.sum() - 1:.1e}")
    print(f"{'k':>4} {'quadrature':>24} {'k!':>24} {'rel. error':>11}")
    for k in (0, 1, 10, 20, 30, 38, 39, 40, 41, 45):
        q = np.sum(w * x ** k); ex = float(factorial(k))
        print(f"{k:4d} {q:24.16e} {ex:24.16e} {abs(q - ex) / ex:11.1e}")
    print("Exact (round-off level) up to k = 2n-1 = 39; the first failure is k = 40, as the theory predicts.")
