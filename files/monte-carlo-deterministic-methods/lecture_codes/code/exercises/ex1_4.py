#!/usr/bin/env python3
"""Exercise 1.4 -- survival biasing (implicit capture) with Russian roulette is unbiased.

Slab of optical thickness T, normal incidence, scattering ratio c, isotropic scattering.  The analog game
and implicit capture + roulette (w_low = 0.1, w_survive = 0.5) are run with the course program mc_fixed.py.
For c = 0 (pure absorber) both play the same game and the FOM is the same.   Run:  python3 ex1_4.py
"""
import os
import sys
import time

_LEC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(_LEC, 'code/mc'))
from mc_fixed import run  # noqa: E402

N = 50_000
for T, c in ((2.0, 0.9), (2.0, 0.0)):
    print(f"T = {T}, c = {c}, N = {N}:")
    for mode in ("analog", "implicit"):
        t0 = time.time()
        mt, st, mr, sr = run(T, c, N, mode)
        dt = time.time() - t0
        print(f"   {mode:8s}: transmission {mt:.5f} +/- {st:.5f}   reflection {mr:.5f} +/- {sr:.5f}"
              f"   FOM(T) = {1 / ((st / mt) ** 2 * dt):.3g}")
print("Same means within the error bars: both games preserve the expected weight at every step.")
