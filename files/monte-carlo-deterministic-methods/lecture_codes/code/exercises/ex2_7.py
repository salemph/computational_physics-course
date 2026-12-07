#!/usr/bin/env python3
"""Exercise 2.7 -- diffusion critical half-thickness of the one-group Ua slab (exact transport: 2.872934 cm).

B^2 = (nu Sig_f - Sig_a)/D.  (a) Marshak: tan(B a) = 1/(2 D B).  (b) extrapolation distance:
a = pi/(2B) - 0.7104 lambda_tr.   Run:  python3 ex2_7.py
"""
import numpy as np
from scipy.optimize import brentq

nu, sf, sc, st = 2.70, 0.065280, 0.013056, 0.32640
sa = sf + sc
D = 1 / (3 * st)
B = np.sqrt((nu * sf - sa) / D)
a_m = brentq(lambda a: np.tan(B * a) - 1 / (2 * D * B), 1e-6, np.pi / (2 * B) - 1e-12)
a_e = np.pi / (2 * B) - 0.7104 / st
ex = 2.872934
print(f"D = {D:.4f} cm,  B = {B:.5f} /cm")
print(f"(a) Marshak:              a = {a_m:.4f} cm   ({100 * (a_m / ex - 1):+.1f} % vs exact {ex})")
print(f"(b) 0.7104 lambda_tr:     a = {a_e:.4f} cm   ({100 * (a_e / ex - 1):+.1f} %)")
