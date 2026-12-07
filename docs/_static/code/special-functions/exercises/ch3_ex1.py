#!/usr/bin/env python3
"""Special functions, Chapter 3, Exercise 1 -- McMahon's asymptotic expansion of the zeros of J_n.

j_{n,s} ~ beta - (mu-1)/(8 beta) - 4(mu-1)(7mu-31)/(3 (8 beta)^3) - ...,   beta = (s + n/2 - 1/4) pi,  mu = 4n^2.
Compare the one-term (beta) and two-term approximations with the exact zeros of J_0.   Run:  python3 ch3_ex1.py
"""
import numpy as np
from scipy.special import jn_zeros          # reference zeros


def mcmahon(n, s, terms):
    b = (s + n / 2 - 0.25) * np.pi; mu = 4 * n * n
    t = [b, -(mu - 1) / (8 * b), -4 * (mu - 1) * (7 * mu - 31) / (3 * (8 * b) ** 3)]
    return sum(t[:terms])


if __name__ == "__main__":
    n = 0
    z = jn_zeros(n, 20)
    print(f"{'s':>3} {'j_0,s':>18} {'1-term err':>11} {'2-term err':>11} {'3-term err':>11}")
    for s in (1, 2, 5, 10, 20):
        print(f"{s:3d} {z[s - 1]:18.12f} {abs(mcmahon(n, s, 1) - z[s - 1]):11.1e} "
              f"{abs(mcmahon(n, s, 2) - z[s - 1]):11.1e} {abs(mcmahon(n, s, 3) - z[s - 1]):11.1e}")
    print("An asymptotic expansion in 1/beta: every extra term helps, and the more the larger s (beta).")
