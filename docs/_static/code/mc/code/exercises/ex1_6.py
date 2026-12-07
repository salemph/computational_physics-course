#!/usr/bin/env python3
"""Exercise 1.6 -- Gaussian trial function psi = exp(-beta r^2) for hydrogen.

<T> = 3 beta/2, <V> = -2 sqrt(2 beta/pi):  E(beta) = 3beta/2 - 2 sqrt(2beta/pi),
minimum at beta* = 8/(9 pi), E* = -4/(3 pi).   Run:  python3 ex1_6.py
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar


def E_numeric(b):
    """<H> by quadrature: psi'' + (2/r) psi' gives the kinetic term"""
    w = lambda r: r * r * np.exp(-2 * b * r * r)
    norm = quad(w, 0, np.inf)[0]
    kin = quad(lambda r: r * r * np.exp(-2 * b * r * r) * (3 * b - 2 * b * b * r * r), 0, np.inf)[0]
    pot = quad(lambda r: -r * np.exp(-2 * b * r * r), 0, np.inf)[0]
    return (kin + pot) / norm


E = lambda b: 1.5 * b - 2 * np.sqrt(2 * b / np.pi)
res = minimize_scalar(E, bounds=(0.01, 2), method="bounded", options={"xatol": 1e-12})
print(f"beta* = {res.x:.6f}  (8/9pi = {8 / (9 * np.pi):.6f});  E* = {res.fun:.6f}  (-4/3pi = {-4 / (3 * np.pi):.6f})")
print(f"check by quadrature at beta*: E = {E_numeric(res.x):.6f}")
print(f"E* - (-1/2) = {res.fun + 0.5:.4f} hartree = {100 * (res.fun + 0.5) / 0.5:.0f} % above the exact ground state")
