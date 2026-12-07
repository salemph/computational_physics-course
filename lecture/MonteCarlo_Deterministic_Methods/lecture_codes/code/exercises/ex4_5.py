#!/usr/bin/env python3
"""Exercise 4.5 -- Doppler coefficient (1/p) dp/dT between 300 and 1000 K at sigma_d = 100 b.

Uses the deterministic slowing-down solution of the course code res/resonance.py.   Run:  python3 ex4_5.py
"""
import os
import sys

_LEC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(_LEC, 'code/res'))
import resonance as R  # noqa: E402

sd = 100.0
p300 = R.p_det(sd, 300.0)[0]
p1000 = R.p_det(sd, 1000.0)[0]
coef = (p1000 - p300) / (p300 * 700.0)
print(f"p(300 K) = {p300:.5f}   p(1000 K) = {p1000:.5f}")
print(f"(1/p) dp/dT = {coef:.3e} per K  ({coef * 1e5:.2f} pcm/K): negative -- the broadened resonance absorbs more.")
