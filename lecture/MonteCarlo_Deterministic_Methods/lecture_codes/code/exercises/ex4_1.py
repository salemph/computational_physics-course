#!/usr/bin/env python3
"""Exercise 4.1 -- asymptotic collision density in hydrogen without absorption: F(E) = S0/E.

For hydrogen (alpha = 0), F(E) = int_E^{Es} F(E') dE'/E' + S(E), with the first collisions at Es.  Solved on a
logarithmic grid (lethargy u = ln(Es/E)): the flux per unit lethargy E phi(E) = E F(E)/Sig_t is constant.
Run:  python3 ex4_1.py
"""
import numpy as np

Es = 1.0e6                                                   # source energy (eV); 1 neutron per second
du = 0.005
u = np.arange(0, 20 + du / 2, du)                           # lethargy u = ln(Es/E)
E = Es * np.exp(-u)
# F(E) = S1(E) + int_E^Es F(E') dE'/E',  S1 = 1/Es (first collision at Es scatters uniformly in [0, Es]).
# Multiply by E and use lethargy: G(u) = E F(E) = E/Es + E * int_0^u F du'  -> march F with the trapezoid rule.
F = np.zeros_like(u)
F[0] = 1.0 / Es
I = 0.0                                                      # int_0^u F(E(u')) du'
for i in range(1, len(u)):
    # F_i = 1/Es + I_{i-1} + du/2 (F_{i-1} + F_i)   (dE'/E' = du')
    F[i] = (1.0 / Es + I + 0.5 * du * F[i - 1]) / (1 - 0.5 * du)
    I += 0.5 * du * (F[i - 1] + F[i])
for uu in (0.5, 2, 5, 10, 20):
    i = int(round(uu / du))
    print(f"u = {uu:5.1f} (E = {E[i]:.3e} eV):  E F(E) = {E[i] * F[i]:.6f}")
print("E F(E) = 1 at every energy below the source: F = S0/E, i.e. constant flux per unit lethargy.")
