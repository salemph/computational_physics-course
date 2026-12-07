#!/usr/bin/env python3
"""Exercise 1.7 -- dominance ratio of a one-group PUb slab, half-thickness 60 cm (diffusion theory).

Symmetric modes cos(B_n x), B_n = (2n+1) pi / (2 a~), a~ = a + 2/3 lambda_tr (Marshak):
DR = (1 + L^2 B0^2)/(1 + 9 L^2 B0^2).  The antisymmetric mode sin(2 B0 x) gives (1 + L^2 B0^2)/(1 + 4 L^2 B0^2).
Run:  python3 ex1_7.py
"""
import numpy as np

nu, sf, sc, st = 2.84, 0.081600, 0.019584, 0.32640
sa = sf + sc
D = 1 / (3 * st); L2 = D / sa
a = 60.0
at = a + 2 / 3 / st
B0 = np.pi / (2 * at)
DRs = (1 + L2 * B0 ** 2) / (1 + 9 * L2 * B0 ** 2)
DRa = (1 + L2 * B0 ** 2) / (1 + 4 * L2 * B0 ** 2)
print(f"D = {D:.4f} cm, L^2 = {L2:.2f} cm^2, a~ = {at:.2f} cm, B0 = {B0:.5f} /cm")
print(f"symmetric first harmonic:     DR = {DRs:.3f},  generations for 1e-3: {np.log(1e-3) / np.log(DRs):.0f}")
print(f"antisymmetric first harmonic: DR = {DRa:.3f},  generations for 1e-3: {np.log(1e-3) / np.log(DRa):.0f}")
print("A symmetric start excites only the symmetric modes (about 140 generations, consistent with the entropy plot);")
print("the antisymmetric mode is fed by noise and sets the generation-to-generation correlation.")
