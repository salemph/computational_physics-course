#!/usr/bin/env python3
"""Special functions, Chapter 3, Exercise 5 -- degeneracies of the circular well and of a square box.

Circular well of radius 1: E = j_{m,s}^2 / 2, degeneracy 1 for m = 0 and 2 for m > 0 (+-m).
Square box of the same area pi (side L = sqrt(pi)): E = pi^2 (nx^2 + ny^2)/(2 L^2) = pi (nx^2 + ny^2)/2.
Run:  python3 ch3_ex5.py
"""
import numpy as np
from scipy.special import jn_zeros

if __name__ == "__main__":
    lev = []
    for m in range(0, 12):
        for s, z in enumerate(jn_zeros(m, 6), 1):
            lev.append((z * z / 2, m, s))
    lev.sort()
    print("Circular well (radius 1):")
    print(f"{'#':>3} {'E':>9} {'m':>3} {'s':>3} {'g':>3} {'cumulative':>11}")
    tot = 0
    for i, (E, m, s) in enumerate(lev[:10], 1):
        g = 1 if m == 0 else 2; tot += g
        print(f"{i:3d} {E:9.4f} {m:3d} {s:3d} {g:3d} {tot:11d}")
    L = np.sqrt(np.pi)
    box = {}
    for nx in range(1, 12):
        for ny in range(1, 12):
            E = np.pi ** 2 * (nx * nx + ny * ny) / (2 * L * L)
            box.setdefault(round(E, 9), []).append((nx, ny))
    print("Square box of the same area (side sqrt(pi)):")
    tot = 0
    for i, E in enumerate(sorted(box)[:10], 1):
        g = len(box[E]); tot += g
        print(f"{i:3d} {E:9.4f}  (nx,ny) = {box[E]}  g = {g}  cumulative {tot}")
    print("The circle has the exact twofold +-m degeneracy (rotational symmetry); the square has the symmetry")
    print("(nx,ny) <-> (ny,nx) and accidental degeneracies (e.g. 1^2+7^2 = 5^2+5^2).  Weyl's law: both have the")
    print("same smoothed level density N(E) ~ Area * E / (2 pi) for large E.")
