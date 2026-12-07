#!/usr/bin/env python3
"""Exercise 6.2 -- relative error and VOV of a rare Bernoulli score.

Score 1 with probability p << 1:  R^2 = (1-p)/(Np) ~ 1/(Np),  VOV ~ 1/(Np).  For p = e^{-10}, N = 2000:
Np = 0.091.  Simulated replicas show that the diagnostics averaged over the replicas that scored are biased
(R ~ 1, VOV ~ 1) -- but both are still far above the acceptance limits.   Run:  python3 ex6_2.py
"""
import numpy as np

rng = np.random.default_rng(8)
p, N = np.exp(-10), 2000
print(f"Np = {N * p:.3f}:  R = {np.sqrt((1 - p) / (N * p)):.2f},  VOV ~ {1 / (N * p):.1f}  (expected values)")
Rs, V = [], []
for _ in range(20000):
    k = rng.binomial(N, p)
    if k == 0:
        continue
    x = np.zeros(N); x[:k] = 1.0
    m = x.mean()
    Rs.append(x.std(ddof=1) / np.sqrt(N) / m)
    d = x - m
    V.append(np.sum(d ** 4) / np.sum(d ** 2) ** 2 - 1 / N)
print(f"replicas that scored: {len(Rs)} of 20000 ({len(Rs) / 20000:.3f}, expected 1 - e^(-Np) = {1 - np.exp(-N * p):.3f})")
print(f"   mean R over them = {np.mean(Rs):.2f},  mean VOV = {np.mean(V):.2f}   (acceptance limits: R < 0.1, VOV < 0.1)")
