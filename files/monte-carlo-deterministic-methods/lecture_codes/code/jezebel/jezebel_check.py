"""jezebel_check.py -- hand checks for detector.inp and its Geant4 version.

1. Jezebel density from the number densities, with gallium (benchmark) and with copper
   (first version of the input), and the volume given by vol=.
2. The Watt spectrum sampler used by the Geant4 code for the first generation:
   sample mean against the exact mean 3a/2 + a^2 b/4.
3. The air sphere at 100 cm: solid-angle fraction, expected number of histories that
   reach it out of 1e8, and the flux per leaking neutron, 1/(4 pi d^2), checked with a
   small Monte Carlo (point source, straight lines, track length in the sphere).

usage: jezebel_check.py [samples] [seed]
"""
import math
import sys
import numpy as np

N = int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 7)
NA = 6.02214076e23

# 1. composition ----------------------------------------------------------------
R = 6.38493
pu = {"Pu-239": (0.037047, 239.0521634), "Pu-240": (0.0017512, 240.0538135),
      "Pu-241": (0.00011674, 241.0568515)}
mass_pu = sum(n * a for n, a in pu.values())
for name, a in (("Ga", 69.723), ("Cu", 63.546)):
    rho = (mass_pu + 0.0013752 * a) * 1e24 / NA
    print(f"Jezebel with {name}: rho = {rho:.4f} g/cm3,"
          f" {name} mass fraction {0.0013752 * a / (mass_pu + 0.0013752 * a):.4%}")
print(f"volume 4/3 pi r^3 = {4 / 3 * math.pi * R**3:.4f} cm3 (input: 1090.3277)\n")

# 2. Watt sampler (same rule as src/main.cc) ----------------------------------------
def watt(a, b, n):
    k = 1 + a * b / 8
    L = a * (k + math.sqrt(k * k - 1))
    m = L / a - 1
    out = np.empty(0)
    while out.size < n:
        x = -np.log(rng.random(2 * n))
        y = -np.log(rng.random(2 * n))
        ok = (y - m * (x + 1)) ** 2 <= b * L * x
        out = np.concatenate([out, L * x[ok]])
    return out[:n]

a, b = 0.966, 2.842
e = watt(a, b, N)
print(f"Watt Pu-239 (a={a}, b={b}): sampled mean {e.mean():.4f} MeV,"
      f" exact {1.5 * a + a * a * b / 4:.4f} MeV\n")

# 3. air sphere ---------------------------------------------------------------------
d = 100.0
frac = R**2 / (4 * d**2)
print(f"air sphere: fraction of directions that hit it = {frac:.4e};"
      f" of 1e8 histories about {1e8 * frac:.3g} reach it")
mu = 2 * rng.random(N) - 1
ph = 2 * np.pi * rng.random(N)
s = np.sqrt(1 - mu**2)
u = np.column_stack([mu, s * np.cos(ph), s * np.sin(ph)])   # x first
c = np.array([d, 0.0, 0.0])
bdot = u @ c
disc = bdot**2 - (c @ c - R**2)
chord = np.where((disc > 0) & (bdot > 0), 2 * np.sqrt(np.clip(disc, 0, None)), 0.0)
V = 4 / 3 * math.pi * R**3
phi = chord.sum() / (V * N)
print(f"flux per leaking neutron: Monte Carlo {phi:.4e} +- {chord.std() / V / math.sqrt(N):.1e} /cm2,"
      f" 1/(4 pi d^2) = {1 / (4 * math.pi * d**2):.4e} /cm2")
print("MAVRIC or Geant4 flux / this number = neutrons leaking from Jezebel per source neutron")
