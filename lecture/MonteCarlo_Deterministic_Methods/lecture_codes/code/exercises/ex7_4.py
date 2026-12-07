#!/usr/bin/env python3
"""Exercise 7.4 -- the first-generation multiplication k_1 is not k_eff.

A uniform (non-fundamental) starting source gives a first-generation ratio that is a weighted mean of
k_0, k_1, ...  (Eq. 1.5).  Iterating generation by generation (power iteration with inactive generations) converges
to k_eff.  Shown with the course code mc/mc_keff.py on the one-group PUb sphere (critical radius 6.082547 cm),
started from a uniform source.   Run:  python3 ex7_4.py
"""
import os
import sys

_LEC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(_LEC, 'code/mc'))
import mc_keff  # noqa: E402

mean, sd, ks, Hs, flux = mc_keff.run('sphere', 6.082547, 'PUb', 2000, 30, 120)
print("generation-by-generation k (uniform starting source):")
print("   " + " ".join(f"{k:.4f}" for k in ks[:10]) + " ...")
print(f"first generation k_1 = {ks[0]:.4f};  converged k_eff = {mean:.4f} +/- {sd:.4f}  (exact 1)")
print("The first generation is a weighted mean over the modes; only the iterated, renormalised fission source")
print("(with inactive generations discarded) converges to k_eff -- what Geant4 must be made to do by hand.")
