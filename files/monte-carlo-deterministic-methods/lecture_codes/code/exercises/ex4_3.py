#!/usr/bin/env python3
"""Exercise 4.3 -- practical width Gamma_p = Gamma sqrt(sigma0/sigma_b) and the NR/WR choice.

Energy lost in one collision: up to (1 - alpha_U) E0 with U-238, up to E0 with hydrogen (alpha_H = 0).
Gamma_p >> (1 - alpha_U) E0: wide resonance (WR); Gamma_p << energy loss: narrow resonance (NR).
Run:  python3 ex4_3.py
"""
import numpy as np

E0, GN, GG, A, SIGP = 6.674, 1.476e-3, 23.0e-3, 238.0508, 10.6
GAM = GN + GG
sig0 = 2.6056e6 * ((A + 1) / A) ** 2 * (GN / GAM) / E0
aU = ((A - 1) / (A + 1)) ** 2
print(f"sigma0 = {sig0:.0f} b, Gamma = {GAM * 1e3:.1f} meV;  energy loss: U-238 up to {(1 - aU) * E0:.3f} eV, H up to {E0:.2f} eV")
for sd in (10, 100, 1000):
    sb = sd + SIGP
    Gp = GAM * np.sqrt(sig0 / sb)
    verdict = "WR (U-238 heavy on this scale)" if Gp > 3 * (1 - aU) * E0 else "intermediate: NR and WR bracket the answer"
    print(f"sigma_d = {sd:5d} b (sigma_b = {sb:7.1f} b): Gamma_p = {Gp:.3f} eV -> {verdict}; for hydrogen always NR (Gamma_p << {E0:.1f} eV)")
