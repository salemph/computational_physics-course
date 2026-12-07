#!/usr/bin/env python3
"""Special functions, Chapter 2, Exercise 2 -- the addition theorem for spherical harmonics.

sum_{m=-l}^{l} |Y_lm(theta, phi)|^2 = (2l+1)/(4 pi),   with Y_lm = Pbar_l^|m|(cos theta) e^{i m phi}/sqrt(2 pi)
and the orthonormal associated Legendre functions of the overflow-free recurrence.  Run:  python3 ch2_ex2.py
"""
import numpy as np


def plm_bar(L, m, x):
    """orthonormal Pbar_l^m(x), l = m..L (int_{-1}^{1} Pbar^2 dx = 1, Condon-Shortley phase)"""
    s = np.sqrt(max(1 - x * x, 0.0))
    p = 1 / np.sqrt(2.0)
    for k in range(1, m + 1):
        p = -np.sqrt((2 * k + 1) / (2 * k)) * s * p
    out = np.zeros(L + 1); out[m] = p
    if L > m:
        out[m + 1] = np.sqrt(2 * m + 3) * x * p
    a = lambda l: np.sqrt((4 * l * l - 1) / (l * l - m * m))
    for l in range(m + 2, L + 1):
        out[l] = a(l) * (x * out[l - 1] - out[l - 2] / a(l - 1))
    return out


if __name__ == "__main__":
    for l, theta in ((5, 0.7), (20, 1.3), (150, 2.9)):
        x = np.cos(theta)
        s = sum(plm_bar(l, abs(m), x)[l] ** 2 / (2 * np.pi) for m in range(-l, l + 1))
        ex = (2 * l + 1) / (4 * np.pi)
        print(f"l = {l:3d}, theta = {theta}:  sum |Y_lm|^2 = {s:.16f}   (2l+1)/4pi = {ex:.16f}   rel. diff {abs(s - ex) / ex:.1e}")
