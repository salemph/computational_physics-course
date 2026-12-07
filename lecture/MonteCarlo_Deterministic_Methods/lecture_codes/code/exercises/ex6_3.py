#!/usr/bin/env python3
"""Exercise 6.3 -- grid convergence index (GCI) of the diffusion eigenvalue (Ua slab, a = 2.872934 cm).

Meshes of 80, 160, 320 cells (course code det/diff1d.py):  p = log2((k1-k2)/(k2-k3)),
GCI = F_s |(k3 - k2)/k3| / (2^p - 1), F_s = 1.25.  Is the exact diffusion eigenvalue inside the band?
Run:  python3 ex6_3.py
"""
import os
import sys

_LEC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(_LEC, 'code/det'))
import math  # noqa: E402
import diff1d  # noqa: E402

nu = diff1d.set_material('Ua')
a = 2.872934
k = [diff1d.power('slab', a, nu, n)[0] for n in (80, 160, 320)]
p = math.log2((k[0] - k[1]) / (k[1] - k[2]))
gci = 1.25 * abs((k[2] - k[1]) / k[2]) / (2 ** p - 1)
kex = diff1d.exact('slab', a, nu)[0]
print("k(80, 160, 320 cells) = " + ", ".join(f"{v:.8f}" for v in k))
print(f"observed order p = {p:.3f},  GCI = {gci:.2e}  ->  band k_320 +- {gci * k[2]:.1e}")
print(f"exact diffusion eigenvalue {kex:.8f}: |k_320 - k_exact| = {abs(k[2] - kex):.1e} -> "
      f"{'inside' if abs(k[2] - kex) <= gci * k[2] else 'outside'} the band")
print("(The transport answer k = 1 is far outside: GCI measures the discretisation error only.)")
