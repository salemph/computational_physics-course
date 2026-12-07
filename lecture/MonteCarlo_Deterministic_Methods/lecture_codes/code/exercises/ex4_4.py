#!/usr/bin/env python3
"""Exercise 4.4 -- histories needed to resolve a difference of 0.0002 in p at 3 sigma.

The escape score is Bernoulli: sigma = sqrt(p(1-p)/N).  Requiring 3 sigma = 0.0002 at p = 0.779 (sigma_d = 10 b)
gives N = p(1-p)/sigma^2.   Run:  python3 ex4_4.py
"""
p, diff = 0.779, 0.0002
sigma = diff / 3
N = p * (1 - p) / sigma ** 2
print(f"sigma = {sigma:.2e}  ->  N = {N:.2e} histories")
print("Monte Carlo and the deterministic slowing-down recurrence solve the same equation exactly, so they must agree")
print("within the statistics; NR and WR change the equation, so they need not.")
