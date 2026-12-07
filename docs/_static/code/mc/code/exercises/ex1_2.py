#!/usr/bin/env python3
"""Exercise 1.2 -- collision versus absorption estimator of the fission production.

Neutrons are born uniformly and isotropically in a bare slab of half-thickness a; we estimate the number
of fission neutrons produced per source neutron (the numerator of k).  Both estimators have the expectation
int nu Sig_f phi dV: the collision estimator scores nu Sig_f/Sig_t at every collision, the absorption
estimator scores nu Sig_f/Sig_a once, when the neutron is absorbed (and nothing if it leaks).
Which variance is smaller depends on leakage: in a small, leaky slab the absorption estimator scores rarely
(large value) and the collision estimator wins; in a large, highly scattering slab almost every history is
absorbed, the absorption score is nearly constant while the number of collisions fluctuates geometrically,
and the absorption estimator wins.
Run:  python3 ex1_2.py
"""
import numpy as np

rng = np.random.default_rng(2024)
nu, sf, sa = 2.84, 0.081600, 0.101184                # PUb fission and absorption cross sections (1/cm)
N = 20_000
print(f"{'a (cm)':>7} {'Sig_s':>6} {'Sig_a/Sig_t':>11} {'collision':>17} {'absorption':>17} {'Var abs/coll':>12}")
for a, ss in ((0.3, 2.0), (3.0, 0.225216), (3.0, 2.0), (10.0, 2.0)):
    st = sa + ss
    coll = np.zeros(N); absn = np.zeros(N)
    for i in range(N):
        x, mu = a * (2 * rng.random() - 1), 2 * rng.random() - 1
        while True:
            x += mu * (-np.log(rng.random()) / st)
            if abs(x) > a:
                break                                 # leaked
            coll[i] += nu * sf / st                   # collision estimator
            if rng.random() < sa / st:
                absn[i] = nu * sf / sa                # absorption estimator
                break
            mu = 2 * rng.random() - 1                 # isotropic scattering
    print(f"{a:7.1f} {ss:6.3f} {sa / st:11.3f} {coll.mean():9.4f}+/-{coll.std() / np.sqrt(N):.4f}"
          f" {absn.mean():9.4f}+/-{absn.std() / np.sqrt(N):.4f} {absn.var() / coll.var():12.2f}")
print("Same expectation in every case.  Small, leaky slab: the collision estimator is better; large, highly")
print("scattering slab: the absorption estimator is better.  Production codes combine the collision,")
print("absorption and track-length estimators of k for this reason.")
