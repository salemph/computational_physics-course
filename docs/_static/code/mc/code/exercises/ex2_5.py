#!/usr/bin/env python3
"""Exercise 2.5 -- Fourier analysis of source iteration (SI) and diffusion synthetic acceleration (DSA).

Infinite homogeneous medium, Sig_t = 1, error mode e^{i lambda x}:
    omega_SI(lambda)  = c A,                                  A = arctan(lambda)/lambda
    omega_DSA(lambda) = c A - c (1 - c A)/(lambda^2/3 + 1 - c)
rho_SI = c (at lambda -> 0);  rho_DSA = max |omega_DSA| <= 0.2247 c.   Run:  python3 ex2_5.py
"""
import numpy as np
from scipy.optimize import minimize_scalar

A = lambda l: np.arctan(l) / l
wsi = lambda l, c: c * A(l)
wdsa = lambda l, c: c * A(l) - c * (1 - c * A(l)) / (l * l / 3 + 1 - c)
for c in (0.5, 0.9, 0.99, 0.999, 1.0):
    lam = np.logspace(-4, 3, 20001)
    w = np.abs(wdsa(lam, c)) if c < 1 else np.abs(A(lam) - 3 * (1 - A(lam)) / lam ** 2)
    i = int(np.argmax(w))
    r = minimize_scalar(lambda l: -abs(wdsa(l, c)) if c < 1 else -abs(A(l) - 3 * (1 - A(l)) / l ** 2),
                        bounds=(lam[max(i - 1, 0)], lam[min(i + 1, len(lam) - 1)]), method="bounded")
    print(f"c = {c:6.3f}:  rho_SI = {wsi(1e-8, c):.4f}   rho_DSA = {-r.fun:.4f} at lambda = {r.x:.3f}"
          f"   rho_DSA/c = {-r.fun / c:.4f}")
print("rho_DSA <= 0.2247 c (maximum at lambda ~ 2.5 for c = 1): DSA converges fast for every c.")
