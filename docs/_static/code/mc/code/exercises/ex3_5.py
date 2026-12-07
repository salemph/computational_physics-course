#!/usr/bin/env python3
"""Exercise 3.5 -- Sturm-sequence count for the finite-difference hydrogen matrix.

Gaussian elimination of H - lambda I (tridiagonal, diagonal d_i, off-diagonal e) gives the pivots
q_1 = d_1 - lambda, q_i = (d_i - lambda) - e^2/q_{i-1}.  By Sylvester's law of inertia the number of negative
pivots equals the number of eigenvalues below lambda.   Run:  python3 ex3_5.py
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal

N, R = 2000, 60.0
h = R / N; r = h * np.arange(1, N)
d = 1 / h ** 2 - 1 / r                                     # l = 0:  H_ii = 1/h^2 - 1/r_i
e = -0.5 / h ** 2


def count_below(lam):
    q, neg = d[0] - lam, 0
    for i in range(len(d)):
        if i:
            q = (d[i] - lam) - e * e / q
        neg += q < 0
    return neg


ev = eigh_tridiagonal(d, np.full(len(d) - 1, e), eigvals_only=True)
for lam in (-0.6, -0.4, -0.1, -0.05, -0.03, -0.02):
    print(f"lambda = {lam:6.2f}: negative pivots = {count_below(lam):3d}   eigenvalues below = {np.sum(ev < lam):3d}")
# bisection for the 2nd eigenvalue with the counting function
a, b = -1.0, 0.0
for _ in range(60):
    m = 0.5 * (a + b)
    a, b = (m, b) if count_below(m) < 2 else (a, m)
print(f"bisection on the count: E_2 = {0.5 * (a + b):.8f}  (eigh: {ev[1]:.8f}, exact -0.125)")
