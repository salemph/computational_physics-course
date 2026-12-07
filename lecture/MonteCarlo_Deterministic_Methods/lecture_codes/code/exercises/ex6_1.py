#!/usr/bin/env python3
"""Exercise 6.1 -- truncation errors of the step and diamond-difference schemes.

Exit flux of mu dpsi/dx + psi = 0 across one cell (r = tau/mu): exact e^{-r}, step 1/(1+r) (local error ~ r^2/2),
diamond (1-r/2)/(1+r/2) (local error ~ r^3/12).  Over T/tau cells the errors add up: global orders 1 and 2.
Run:  python3 ex6_1.py
"""
import numpy as np

print(f"{'r':>7} {'step err':>10} {'r^2/2':>10} {'diamond err':>12} {'r^3/12':>10}")
for r in (0.2, 0.1, 0.05, 0.025):
    print(f"{r:7.3f} {abs(1 / (1 + r) - np.exp(-r)):10.2e} {r * r / 2:10.2e} "
          f"{abs((1 - r / 2) / (1 + r / 2) - np.exp(-r)):12.2e} {r ** 3 / 12:10.2e}")
T, mu = 2.0, 0.5
print(f"global error of the exit flux through T = {T} mfp at mu = {mu}:")
prev = None
for n in (10, 20, 40, 80, 160):
    r = T / n / mu
    es = abs((1 / (1 + r)) ** n - np.exp(-T / mu)); ed = abs(((1 - r / 2) / (1 + r / 2)) ** n - np.exp(-T / mu))
    o = f"  orders {np.log2(prev[0] / es):.2f} {np.log2(prev[1] / ed):.2f}" if prev else ""
    print(f"   {n:4d} cells: step {es:.2e}  diamond {ed:.2e}{o}")
    prev = (es, ed)
