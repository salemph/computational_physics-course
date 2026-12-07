#!/usr/bin/env python3
"""Exercise 2.1 -- the P1 equations and the Marshak boundary condition.

P1: psi(mu) = (phi + 3 mu J)/2.  Incoming partial current at the right face:
J^- = int_{-1}^{0} |mu| psi dmu = phi/4 - J/2.  J^- = 0  <=>  J = phi/2  <=>  phi/2 + D phi' = 0  (J = -D phi').
Checked by quadrature, and by solving the P1 (= diffusion) slab eigenvalue problem with the Marshak condition.
Run:  python3 ex2_1.py
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

for phi, J in ((1.0, 0.0), (1.0, 0.3), (2.0, -0.5)):
    psi = lambda mu: 0.5 * (phi + 3 * mu * J)
    Jm = quad(lambda mu: abs(mu) * psi(mu), -1, 0)[0]
    print(f"phi = {phi}, J = {J:5.2f}:  J^- by quadrature = {Jm:.6f},  phi/4 - J/2 = {phi / 4 - J / 2:.6f}")
# Marshak condition in the diffusion eigenvalue problem of a bare Ua slab of half-thickness a
nu, sf, sa, st = 2.70, 0.065280, 0.078336, 0.32640
D = 1 / (3 * st)
a = 2.872934
B = brentq(lambda B: np.tan(B * a) - 1 / (2 * D * B), 1e-6, np.pi / (2 * a) - 1e-9)
x = a; phi, dphi = np.cos(B * x), -B * np.sin(B * x)
print(f"diffusion mode cos(Bx), B = {B:.6f}/cm:  at x = a, phi/2 + D phi' = {phi / 2 + D * dphi:.1e}"
      f"   J^- = phi/4 - J/2 = {phi / 4 + D * dphi / 2:.1e}")
