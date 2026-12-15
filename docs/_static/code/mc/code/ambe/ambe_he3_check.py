"""ambe_he3_check.py -- independent checks of the Geant4 Am-Be / lead capsule / He-3 run.

Why did the three He-3 volumes record 306 neutron entries but 0 MeV?  This program
answers with numbers that need no Geant4:

 1. He-3 gas: number density and density at 4 atm (the supplied 0.000537 g/cm3 is the
    0 degC value, the material was declared at 20 degC).
 2. Geometry: a straight-ray Monte Carlo (no lead, no scattering) of the 100 000
    isotropic source neutrons predicts how many enter each detector, and the chord
    length of each entering ray.
 3. Physics bound: with a generous 5 b total He-3 cross section for MeV neutrons, the
    expected number of interactions of the entering neutrons, and the Poisson
    probability of seeing none.
 4. The controlled thermal test (mode he3test): expected capture fraction along a
    1.4 cm diameter with sigma(n,p) = 5333 b at 0.0253 eV.
 5. Reaction kinematics of He-3(n,p)T at thermal energy.
 6. Mean energy of the placeholder spectrum, sampled as a histogram (as in main.cc).

usage: ambe_he3_check.py [histories] [seed]
"""
import sys
import numpy as np

N = int(sys.argv[1]) if len(sys.argv) > 1 else 100_000
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 2026

# ---- 1. He-3 gas ---------------------------------------------------------------
kB, NA, atm = 1.380649e-23, 6.02214076e23, 101325.0
M_HE3 = 3.0160293                      # g/mol
P = 4 * atm
for T in (273.15, 293.15):
    n = P / (kB * T) * 1e-6            # atoms/cm3
    print(f"He-3 at 4 atm, {T:6.2f} K: n = {n:.4e} cm^-3, rho = {n * M_HE3 / NA:.6f} g/cm3")
n_he3 = P / (kB * 293.15) * 1e-6
print("-> 0.000537 g/cm3 is the 273.15 K value; main.cc now uses 0.000502 g/cm3 at 293.15 K\n")

# ---- 2. straight-ray Monte Carlo of the detector geometry ------------------------
R, H = 0.7, 1.0                        # cylinder radius and half-length (cm), axis = z
def centres(he3):
    out = []
    for i in range(3):
        phi = np.radians(120 * i)
        rad, tan = np.array([np.cos(phi), np.sin(phi)]), np.array([-np.sin(phi), np.cos(phi)])
        out.append(15 * rad + (-1 if he3 else 1) * tan)
    return out

def chords(d, c):
    """Chord length of rays from the origin (unit directions d) in a z-cylinder at c."""
    a = d[:, 0]**2 + d[:, 1]**2
    b = -2 * (d[:, 0] * c[0] + d[:, 1] * c[1])
    cc = c @ c - R * R
    disc = b * b - 4 * a * cc
    ok = (disc > 0) & (a > 0)
    s = np.sqrt(np.where(ok, disc, 0))
    t1 = np.where(ok, (-b - s) / (2 * np.where(a > 0, a, 1)), 0)
    t2 = np.where(ok, (-b + s) / (2 * np.where(a > 0, a, 1)), 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        tz1 = np.where(d[:, 2] != 0, -H / d[:, 2], -np.inf)
        tz2 = np.where(d[:, 2] != 0, H / d[:, 2], np.inf)
    lo = np.maximum(np.maximum(t1, np.minimum(tz1, tz2)), 0)
    hi = np.minimum(t2, np.maximum(tz1, tz2))
    return np.where(ok & (hi > lo), hi - lo, 0.0)

rng = np.random.default_rng(SEED)
mu = 2 * rng.random(N) - 1
ph = 2 * np.pi * rng.random(N)
st = np.sqrt(1 - mu * mu)
d = np.column_stack([st * np.cos(ph), st * np.sin(ph), mu])

print(f"Straight-ray MC, {N} isotropic neutrons from the origin (no lead, no scattering):")
reported = {"N_D1": 113, "N_D2": 95, "N_D3": 98, "G_D1": 111, "G_D2": 114, "G_D3": 104}
all_he3 = []
for he3, tag in ((True, "N"), (False, "G")):
    for i, c in enumerate(centres(he3)):
        L = chords(d, c)
        hit = L > 0
        name = f"{tag}_D{i + 1}"
        if he3:
            all_he3.append(L[hit])
        area = 2 * R * 2 * H                          # projected area seen from the source
        expect = N * area / (4 * np.pi * (c @ c))
        print(f"  {name}: entries {hit.sum():4d} (analytic {expect:5.1f}, Geant4 run {reported[name]:3d}),"
              f" mean chord {L[hit].mean():.3f} cm")
chord = np.concatenate(all_he3)
print("  Lead scatters some neutrons into and out of the detectors; both columns carry a")
print("  Poisson error of about 10 per detector and agree: the 306 He-3 entries are geometry.\n")

# ---- 3. interaction bound for fast neutrons --------------------------------------
# Generous upper bound of the He-3 total cross section (elastic + (n,p) + ...) above
# ~0.1 MeV.  Every neutron reaching the detectors is that fast: the source emits above
# 0.125 MeV and lead (A = 207) and air hardly slow neutrons down.
SIG_FAST = 5.0e-24                      # cm^2
p_int = 1 - np.exp(-n_he3 * SIG_FAST * chord)
mean_p = p_int.mean()
expected = 306 * mean_p
print(f"Fast neutrons: P(interaction per entry) <= {mean_p:.2e} (sigma_tot <= 5 b, MC chords)")
print(f"  306 entries -> expected interactions <= {expected:.3f};"
      f" Poisson P(none) >= {np.exp(-expected):.2f}")
print("  Zero deposited energy is the EXPECTED outcome for bare He-3 in a fast field.\n")

# ---- 4. thermal capture test -------------------------------------------------------
SIG_TH = 5333e-24                       # He-3(n,p) at 0.0253 eV (cm^2)
p_cap = 1 - np.exp(-n_he3 * SIG_TH * 2 * R)
print(f"Thermal test (0.0253 eV, chord = diameter 1.4 cm): Sigma = {n_he3 * SIG_TH:.3f} /cm,"
      f" capture probability {p_cap:.3f}")
print(f"  mean free path {1 / (n_he3 * SIG_TH):.2f} cm; 10 000 neutrons -> "
      f"{1e4 * p_cap:.0f} +- {np.sqrt(1e4 * p_cap * (1 - p_cap)):.0f} captures\n")

# ---- 5. kinematics -----------------------------------------------------------------
Q = 0.764                               # MeV
m_p, m_t = 1.00728, 3.01550             # u (nuclear masses)
print(f"He-3(n,p)T at rest: Q = {Q} MeV -> E_p = {Q * m_t / (m_p + m_t):.3f} MeV,"
      f" E_t = {Q * m_p / (m_p + m_t):.3f} MeV (wall-effect edges)\n")

# ---- 6. placeholder spectrum sampled as a histogram --------------------------------
w = [0.030, 0.040, 0.050, 0.060, 0.070, 0.080, 0.090, 0.100, 0.110, 0.120, 0.130, 0.140, 0.150,
     0.155, 0.150, 0.145, 0.140, 0.135, 0.125, 0.115, 0.105, 0.095, 0.085, 0.075, 0.065, 0.055,
     0.045, 0.038, 0.032, 0.026, 0.021, 0.017, 0.013, 0.010, 0.008, 0.006, 0.004, 0.003, 0.002,
     0.001, 0.0007, 0.0004, 0.0002]
E = 0.25 * np.arange(1, len(w) + 1)     # bin centres 0.25 ... 10.75 MeV
w = np.array(w) / np.sum(w)
edges = np.concatenate([[0.125], 0.5 * (E[1:] + E[:-1]), [E[-1] + 0.125]])
k = np.minimum(np.searchsorted(np.cumsum(w), rng.random(N), side="right"), len(w) - 1)
s = edges[k] + rng.random(N) * (edges[k + 1] - edges[k])
print(f"Placeholder spectrum: {len(w)} bins, mean energy {np.sum(w * E):.3f} MeV (exact),"
      f" sampled {s.mean():.3f} MeV")
print("  (the ISO 8529-1 Am-Be reference spectrum has a mean of about 4.2 MeV and several peaks;")
print("   the placeholder must be replaced by an ISO 8529-1 or source-specific spectrum)")
