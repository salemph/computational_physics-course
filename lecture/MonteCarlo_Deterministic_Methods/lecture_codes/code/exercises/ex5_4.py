#!/usr/bin/env python3
"""Exercise 5.4 -- why DSA needs about 10 iterations for every c.

rho_DSA <= 0.2247 c < 0.23 for all c <= 1 (Eq. 2.10), so reducing the error by 1e-8 needs at most
ln(1e-8)/ln(0.23) ~ 13 iterations; source iteration needs ln(1e-8)/ln(c).   Run:  python3 ex5_4.py
"""
import numpy as np

for c in (0.5, 0.9, 0.99, 0.999):
    rho = 0.2247 * c
    print(f"c = {c:6.3f}: SI needs {np.log(1e-8) / np.log(c):9.0f} iterations,"
          f"  DSA at most {np.log(1e-8) / np.log(rho):4.1f}")
print("Table 5.2 measures 10 DSA iterations for every c: the finite slab damps the worst Fourier modes.")
