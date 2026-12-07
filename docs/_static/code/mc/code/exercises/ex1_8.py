#!/usr/bin/env python3
"""Exercise 1.8 -- multiplicity generating function G(z) = sum_nu p_nu z^nu.

G(1) = 1,  G'(1) = nu_bar,  G''(1) = <nu(nu-1)>,  Diven factor D = G''(1)/G'(1)^2,
Var(nu) = G''(1) + G'(1) - G'(1)^2.  The distribution below is illustrative (nu_bar ~ 2.41, typical of
thermal fission of U-235); replace it by evaluated data for a real nuclide.   Run:  python3 ex1_8.py
"""
import numpy as np

p = np.array([0.0317, 0.1720, 0.3363, 0.3038, 0.1295, 0.0244, 0.0023])    # p_0 .. p_6 (illustrative)
G = np.polynomial.Polynomial(p)
G1, dG, d2G = G(1.0), G.deriv(1)(1.0), G.deriv(2)(1.0)
nu = np.arange(len(p))
print(f"G(1) = {G1:.4f}")
print(f"nu_bar = G'(1) = {dG:.4f}       (direct: {np.sum(nu * p):.4f})")
print(f"<nu(nu-1)> = G''(1) = {d2G:.4f}  (direct: {np.sum(nu * (nu - 1) * p):.4f})")
print(f"Diven factor D = G''(1)/G'(1)^2 = {d2G / dG ** 2:.4f}")
print(f"Var(nu) = G''(1) + G'(1) - G'(1)^2 = {d2G + dG - dG ** 2:.4f}   (direct: {np.sum(nu ** 2 * p) - np.sum(nu * p) ** 2:.4f})")
