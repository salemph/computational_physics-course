#!/usr/bin/env python3
"""Exercise 1.1 -- sampling a uniform point inside a sphere and on its surface.

Inside: F(r) = r^3/R^3 = xi  ->  r = R xi^(1/3); direction isotropic: mu = 2 xi2 - 1, phi = 2 pi xi3.
Surface: r = R with the same isotropic (mu, phi).  Sampling theta uniformly instead of mu = cos(theta)
crowds the points at the poles.   Run:  python3 ex1_1.py
"""
import numpy as np

rng = np.random.default_rng(12345)
N, R = 1_000_000, 1.0

r = R * rng.random(N) ** (1 / 3)
mu = 2 * rng.random(N) - 1
print("uniform point in a sphere, r = R xi^(1/3):")
print(f"   <r^3>/R^3 = {np.mean(r ** 3):.4f}  (uniform volume: 1/2);   <r>/R = {np.mean(r):.4f}  (exact 3/4)")
print(f"   fraction inside r < R/2 = {np.mean(r < R / 2):.4f}  (exact 1/8 = 0.125)")
print("isotropic direction on the surface:")
for lab, m in (("mu = 2 xi - 1      ", mu), ("theta = pi xi (bad)", np.cos(np.pi * rng.random(N)))):
    cap = np.mean(m > np.cos(0.2))                     # polar cap of half-angle 0.2 rad
    print(f"   {lab}: fraction in the polar cap theta < 0.2 = {cap:.5f}"
          f"   (uniform on the sphere: (1-cos 0.2)/2 = {(1 - np.cos(0.2)) / 2:.5f})")
