#!/usr/bin/env python3
"""Exercise 5.3 -- autocorrelation time of an AR(1) process and the blocking plateau.

X_{n+1} = lambda X_n + eps_n:  rho(t) = lambda^t,  tau_int = 1/2 + sum_{t>=1} lambda^t = (1+lambda)/(2(1-lambda)).
The blocked error of the mean reaches a plateau sqrt(2 tau_int) times the naive error.   Run:  python3 ex5_3.py
"""
import numpy as np

rng = np.random.default_rng(5)
N = 2 ** 20
for lam in (0.5, 0.9, 0.95):
    eps = rng.standard_normal(N)
    X = np.empty(N); X[0] = 0.0
    for i in range(1, N):
        X[i] = lam * X[i - 1] + eps[i]
    tau = (1 + lam) / (2 * (1 - lam))
    naive = X.std() / np.sqrt(N)
    print(f"lambda = {lam}: tau_int = {tau:.2f}, predicted plateau/naive = sqrt(2 tau) = {np.sqrt(2 * tau):.2f}")
    Y = X.copy()
    for level in range(14):
        err = Y.std() / np.sqrt(len(Y))
        if level % 2 == 0:
            print(f"   block size {2 ** level:5d}: error of the mean / naive = {err / naive:.2f}")
        Y = 0.5 * (Y[0::2] + Y[1::2])
