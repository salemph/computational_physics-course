#!/usr/bin/env python3
"""Exercise 3.3 -- how many collision orders for the T = 2, c = 0.9 transmission to 1e-6?

T_n ~ T_10 rho^{n-10} with rho = rho(c P^T) = 0.704717 and T_10 = 0.003362 (Section 3.5): the tail after N is
T_N rho/(1 - rho) < 1e-6.   Run:  python3 ex3_3.py
"""
import numpy as np

T10, rho = 0.003362, 0.704717
N = 10 + np.log(1e-6 * (1 - rho) / (rho * T10)) / np.log(rho)
print(f"N >= {N:.2f}  ->  {int(np.ceil(N))} collision orders")
for n in (20, 30, 35, 36, 40):
    print(f"   N = {n}: tail ~ {T10 * rho ** (n - 10) * rho / (1 - rho):.2e}")
