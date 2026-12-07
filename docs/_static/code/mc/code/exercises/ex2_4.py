#!/usr/bin/env python3
"""Exercise 2.4 -- diamond-difference transmission factor and its Pade origin.

Diamond difference (q = 0):  psi_out/psi_in = (1 - x/2)/(1 + x/2),  x = tau/mu  -- the [1/1] Pade approximant of
e^{-x}: error ~ x^3/12, second order, but NEGATIVE for x > 2.  Step characteristic: e^{-x} (exact for a flat
source), always positive.  Step (implicit Euler): 1/(1+x), first order.   Run:  python3 ex2_4.py
"""
import numpy as np

print(f"{'x = tau/mu':>10} {'exp(-x)':>10} {'diamond':>10} {'step 1/(1+x)':>13} {'DD error':>10} {'x^3/12':>9}")
for x in (0.01, 0.1, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0):
    dd = (1 - x / 2) / (1 + x / 2)
    print(f"{x:10.2f} {np.exp(-x):10.5f} {dd:10.5f} {1 / (1 + x):13.5f} {abs(dd - np.exp(-x)):10.2e} {x ** 3 / 12:9.2e}")
print("Diamond difference becomes negative (unphysical) for x > 2: cells must be thinner than 2 mu mean free paths.")
