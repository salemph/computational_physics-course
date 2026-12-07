#!/usr/bin/env python3
"""Exercise 2.8 -- angular redistribution coefficients of spherical S_N.

Conservative form:  mu/r^2 d(r^2 psi)/dr + 1/r d[(1-mu^2) psi]/dmu + Sig_t psi = q.
The mu-derivative is differenced with coefficients alpha_{n+1/2} = alpha_{n-1/2} - mu_n w_n, alpha_{1/2} = 0,
fixed by requiring that a spatially flat, isotropic flux is preserved.  Since sum w_n mu_n = 0, alpha_{N+1/2} = 0
as well, so the sweep starts at mu = -1 (the starting direction) where the redistribution term vanishes.
Run:  python3 ex2_8.py
"""
import numpy as np

for N in (2, 4, 8, 16):
    mu, w = np.polynomial.legendre.leggauss(N)          # ordinates ordered from mu = -1 upward
    alpha = np.concatenate([[0.0], -np.cumsum(mu * w)])
    print(f"S_{N}: alpha_(n+1/2) = " + " ".join(f"{a:.4f}" for a in alpha))
    print(f"       alpha_(1/2) = {alpha[0]:.1e}, alpha_(N+1/2) = {alpha[-1]:.1e}, all >= 0: {bool(np.all(alpha >= -1e-14))}")
# flat isotropic flux: the discrete redistribution term must reproduce d/dmu[(1-mu^2) psi] integrated = 0 and the
# continuous term: sum_n (alpha_{n+1/2} - alpha_{n-1/2}) psi = -sum mu_n w_n psi; for psi = const -> 0 net flux
mu, w = np.polynomial.legendre.leggauss(8)
alpha = np.concatenate([[0.0], -np.cumsum(mu * w)])
print("flat flux psi = 1: (alpha_{n+1/2} - alpha_{n-1/2})/w_n = -mu_n, so the angular term (times Delta A/Delta V ~ 2/r) cancels the 2 mu psi/r")
print("   part of the streaming term exactly:", np.allclose((alpha[1:] - alpha[:-1]) / w, -mu))
