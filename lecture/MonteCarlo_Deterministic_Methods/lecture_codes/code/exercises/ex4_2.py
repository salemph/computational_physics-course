#!/usr/bin/env python3
"""Exercise 4.2 -- area conservation of the Doppler line shape and the infinite-dilution resonance integral.

int psi(x, xi) dx = pi for every xi (Fubini), hence I_inf = int sigma_g dE/E ~ pi sigma0 Gamma_g/(2 E0),
evaluated for the 6.674 eV U-238 resonance of Chapter 4 and compared with the 4-50 eV integral of the course
code (128.3 b).   Run:  python3 ex4_2.py
"""
import os
import sys

_LEC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(_LEC, 'code/res'))
import numpy as np  # noqa: E402
import resonance as R  # noqa: E402

TRAPZ = getattr(np, 'trapezoid', None) or np.trapz      # NumPy 2 / NumPy 1

for T in (0, 300, 1000):
    xi = None if T == 0 else R.GAM / np.sqrt(4 * R.E0 * R.KB * T / R.A)
    x = np.linspace(-400, 400, 40001)
    area = TRAPZ([R.psi(v, xi) for v in x], x) + 2 / 400    # + analytic Lorentzian tails beyond |x| = 400
    print(f"T = {T:4d} K: int psi dx = {area:.5f}   (pi = {np.pi:.5f})")
I_inf = np.pi * R.SIG0 * R.GG / (2 * R.E0)
E, du, sg, sn = R.xs_table(300)
I_num = float(np.sum(0.5 * (sg[1:] + sg[:-1])) * du)
print(f"sigma0 = {R.SIG0:.0f} b;  I_inf ~ pi sigma0 Gamma_g/(2 E0) = {I_inf:.1f} b;  numerical 4-50 eV at 300 K: {I_num:.2f} b")
print("The 0.1 % difference: Lorentzian tails outside 4-50 eV and the sqrt(E0/E) factor.")
