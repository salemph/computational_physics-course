#!/usr/bin/env python3
"""Exercise 1.5 -- local energy of psi = e^{-alpha r} and its variance.

E_L = -alpha^2/2 + (alpha-1)/r.  Under |psi|^2 r^2 ~ r^2 e^{-2 alpha r}: <1/r> = alpha, <1/r^2> = 2 alpha^2, so
E(alpha) = alpha^2/2 - alpha  and  Var(E_L) = alpha^2 (alpha-1)^2.
Check by sampling r directly from its density (a Gamma(3, 1/(2 alpha)) distribution).   Run:  python3 ex1_5.py
"""
import numpy as np

rng = np.random.default_rng(1)
print(f"{'alpha':>6} {'E exact':>9} {'E sampled':>10} {'Var exact':>10} {'Var sampled':>12}")
for a in (0.6, 0.9, 1.0, 1.2, 1.4):
    r = rng.gamma(3.0, 1.0 / (2 * a), 2_000_000)
    EL = -a * a / 2 + (a - 1) / r
    print(f"{a:6.2f} {a * a / 2 - a:9.5f} {EL.mean():10.5f} {a * a * (a - 1) ** 2:10.5f} {EL.var():12.5f}")
print("Var(E_L) = 0 only at alpha = 1, the exact ground state (zero-variance principle).")
