#!/usr/bin/env python3
"""Exercise 2.3 -- Gauss exactness and the double-Gauss rule.

An N-point Gauss-Legendre rule is exact for degree <= 2N-1.  A double-Gauss rule (N/2 points on each half
range) integrates the half-range moment int_0^1 mu psi dmu exactly when psi is a polynomial of degree <= N-2
on each half range -- even if psi jumps at mu = 0 (as the angular flux does at a vacuum boundary).
Run:  python3 ex2_3.py
"""
import numpy as np

N = 8
x, w = np.polynomial.legendre.leggauss(N)
print(f"{N}-point Gauss-Legendre on x^k:")
for k in (2 * N - 2, 2 * N - 1, 2 * N, 2 * N + 2):
    ex = 2 / (k + 1) if k % 2 == 0 else 0.0
    print(f"   k = {k:2d}: error {abs(np.sum(w * x ** k) - ex):.1e}")
# double Gauss: N/2 points mapped to (0,1) and to (-1,0)
xh, wh = np.polynomial.legendre.leggauss(N // 2)
xp, wp = 0.5 * (xh + 1), 0.5 * wh
psi_plus = lambda m: 1 + 2 * m - 3 * m ** 2 + m ** (N - 2)           # degree N-2 on (0,1]
psi_minus = lambda m: 0.2 - m ** 3                                   # different polynomial on [-1,0): a jump at 0
exact_plus = 1 / 2 + 2 / 3 - 3 / 4 + 1 / N                           # int_0^1 mu psi_plus dmu
dg = np.sum(wp * xp * psi_plus(xp))
xf, wf = np.polynomial.legendre.leggauss(N)
psi = lambda m: np.where(m > 0, psi_plus(m), psi_minus(m))
fg = np.sum(wf * np.maximum(xf, 0) * psi(xf))                        # full-range Gauss on the half-range moment
print(f"half-range moment int_0^1 mu psi dmu = {exact_plus:.15f}")
print(f"   double-Gauss S_{N}: error {abs(dg - exact_plus):.1e}")
print(f"   Gauss-Legendre S_{N} over [-1,1] (kink at 0): error {abs(fg - exact_plus):.1e}")
