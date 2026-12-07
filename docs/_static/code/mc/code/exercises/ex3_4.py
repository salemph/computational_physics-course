#!/usr/bin/env python3
"""Exercise 3.4 -- Neumann series in an infinite medium: phi = sum c^n / Sig_t = 1/Sig_a.

Check by a Monte Carlo count of collisions per source neutron (the n-th collision density is c^n).
Run:  python3 ex3_4.py
"""
import numpy as np

rng = np.random.default_rng(11)
st = 1.0
for c in (0.5, 0.9, 0.99):
    ncoll = rng.geometric(1 - c, 1_000_000)                 # collisions until absorption
    phi_mc = ncoll.mean() / st                              # flux = collision density / Sig_t
    series = sum(c ** n for n in range(2000)) / st
    print(f"c = {c}: MC phi = {phi_mc:.4f}   Neumann sum = {series:.4f}   1/Sig_a = {1 / (st * (1 - c)):.4f}"
          f"   (orders for 1e-6: {int(np.ceil(np.log(1e-6 * (1 - c)) / np.log(c)))})")
