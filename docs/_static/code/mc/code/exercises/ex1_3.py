#!/usr/bin/env python3
"""Exercise 1.3 -- pure absorber: relative error of a Bernoulli score.

Score 1 with probability p = e^{-T}:  R = sqrt((1-p)/(N p));  R = 0.01 needs N = (1-p)/(1e-4 p).
A Monte Carlo check with N = (1-p)/(1e-4 p) histories confirms R ~ 0.01.   Run:  python3 ex1_3.py
"""
import numpy as np

rng = np.random.default_rng(7)
for T in (2, 5, 10):
    p = np.exp(-T)
    N = (1 - p) / (1e-4 * p)
    line = f"T = {T:2d} mfp: p = {p:.3e}, N(1%) = {N:.2e} histories"
    if N < 2e7:
        n = int(N)
        hits = rng.binomial(n, p)                       # transmitted histories (score 1)
        m = hits / n
        line += f";  MC with N = {n}: T_est = {m:.4e}, R = {np.sqrt(m * (1 - m) / n) / m:.4f}"
    print(line)
print("The cost grows like e^T: the deep-penetration problem.")
