#!/usr/bin/env python3
"""Exercise 2.6 -- Case's discrete eigenvalue for c = 0.8, against diffusion.

1 = c nu0 artanh(1/nu0);  the asymptotic flux decays like exp(-x/nu0).  Diffusion: 1/nu0 ~ sqrt(3(1-c)).
For c -> 1, artanh(1/nu0) = 1/nu0 + 1/(3 nu0^3) + ...  gives 1 - c ~ c/(3 nu0^2): the two agree.
Run:  python3 ex2_6.py
"""
import numpy as np
from scipy.optimize import brentq

print(f"{'c':>6} {'nu0':>10} {'1/nu0':>9} {'sqrt(3(1-c))':>13} {'diffusion/transport':>20}")
for c in (0.3, 0.5, 0.8, 0.9, 0.99, 0.999):
    nu0 = brentq(lambda v: c * v * np.arctanh(1 / v) - 1, 1 + 1e-15, 1e4)
    d = np.sqrt(3 * (1 - c))
    print(f"{c:6.3f} {nu0:10.5f} {1 / nu0:9.5f} {d:13.5f} {d * nu0:20.4f}")
print("c = 0.8: 1/nu0 = 0.71041 against 0.77460 -- diffusion over-estimates the decay rate by 9 %.")
