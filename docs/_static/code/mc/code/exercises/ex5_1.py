#!/usr/bin/env python3
"""Exercise 5.1 -- dominance ratio with a Wielandt shift.

DR_W = (1/k0 - 1/ke)/(1/k1 - 1/ke), with k0 = 2.24307, k1 = 0.976 k0, ke = k0 + 0.05 (a = 100 cm slab).
Iterations for a factor 1e-10: ln(1e-10)/ln(DR).   Run:  python3 ex5_1.py
"""
import numpy as np

k0 = 2.24307; k1 = 0.976 * k0; ke = k0 + 0.05
DRW = (1 / k0 - 1 / ke) / (1 / k1 - 1 / ke)
print(f"1/k0 = {1 / k0:.6f}, 1/k1 = {1 / k1:.6f}, 1/ke = {1 / ke:.6f}")
print(f"DR (power iteration) = {k1 / k0:.3f}: {np.log(1e-10) / np.log(k1 / k0):.0f} iterations for 1e-10")
print(f"DR_W (Wielandt)      = {DRW:.3f}: {np.log(1e-10) / np.log(DRW):.0f} iterations for 1e-10  (Table 5.1: 28)")
for shift in (0.5, 0.2, 0.05, 0.01):
    ke = k0 + shift
    d = (1 / k0 - 1 / ke) / (1 / k1 - 1 / ke)
    print(f"   ke = k0 + {shift:5.2f}: DR_W = {d:.3f}, iterations {np.log(1e-10) / np.log(d):5.0f}")
