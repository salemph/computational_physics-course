#!/usr/bin/env python3
"""Special functions, Chapter 3, Exercise 3 -- annular well a < r < 1 (a = 0.5), m = 0, hard walls.

Exact: R = J_0(kr) Y_0(ka) - J_0(ka) Y_0(kr) vanishes at r = a, and at r = 1 when
J_0(ka) Y_0(k) - J_0(k) Y_0(ka) = 0.  Thin annulus: k_1 ~ pi/(1-a).
Numerov for u = sqrt(r) R:  u'' + [2E + 1/(4r^2)] u = 0, u(a) = u(1) = 0.  The origin is excluded, so no
special start is needed: u_0 = 0, u_1 = tiny.   Run:  python3 ch3_ex3.py
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import j0, y0

A = 0.5


def u_end(E, N):
    h = (1 - A) / N; r = A + h * np.arange(N + 1)
    c = 1 + h * h * (2 * E + 0.25 / r ** 2) / 12
    u = np.zeros(N + 1); u[1] = 1e-6
    for n in range(1, N):
        u[n + 1] = ((12 - 10 * c[n]) * u[n] - c[n - 1] * u[n - 1]) / c[n + 1]
    return u[-1]


if __name__ == "__main__":
    f = lambda k: j0(k * A) * y0(k) - j0(k) * y0(k * A)
    k1 = brentq(f, 5.0, 7.0, xtol=1e-15)
    E1 = k1 * k1 / 2
    print(f"exact:  k_1 = {k1:.9f},  E_1 = {E1:.7f}   (thin-annulus estimate pi/(1-a) = {np.pi / (1 - A):.3f})")
    for N in (25, 50, 100, 200, 400):
        E = brentq(lambda E: u_end(E, N), 0.8 * E1, 1.2 * E1, xtol=1e-14)
        print(f"Numerov N = {N:4d}:  E_1 = {E:.10f}   |dE| = {abs(E - E1):.1e}")
    print("Fourth-order convergence without any special start: the singular point r = 0 is outside the domain.")
