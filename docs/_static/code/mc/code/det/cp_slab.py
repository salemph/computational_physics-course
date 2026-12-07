#!/usr/bin/env python3
"""cp_slab.py -- collision-probability (integral transport) k-eigenvalue, bare slab.
(Illustrative solver for the survey section; Python only.)

Integral form of the one-group equation with flat-flux regions i = 1..I:
   Sig_t V_j phi_j = sum_i P_ij V_i q_i ,     q_i = Sig_s phi_i + nu Sig_f phi_i / k
P_ij = probability that a neutron born uniformly and isotropically in region i
makes its next collision in region j.  Slab geometry, homogeneous medium,
optical thicknesses tau_i (Lewis & Miller 1984, Sec. 5-3):
   P_ii = 1 - (1/tau_i) [ 1/2 - E3(tau_i) ]
   P_ij = (1/(2 tau_i)) [ E3(t) - E3(t+tau_i) - E3(t+tau_j) + E3(t+tau_i+tau_j) ] ,
          t = optical distance between the facing edges of i and j,
E3 = exponential integral (DLMF 8.19).  Full slab -a..a, vacuum on both faces.

usage: python3 cp_slab.py 2.872934 Ua 200
"""
import sys
import numpy as np
from scipy.special import expn

MATERIALS = {
    'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
    'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
}


def cp_matrix(I, tau):
    P = np.zeros((I, I))
    E3 = lambda x: expn(3, x)
    for i in range(I):
        P[i, i] = 1.0 - (0.5 - E3(tau)) / tau
        for j in range(I):
            if j != i:
                t = (abs(i - j) - 1) * tau
                P[i, j] = (E3(t) - 2 * E3(t + tau) + E3(t + 2 * tau)) / (2 * tau)
    return P


def keff(a, mat, I):
    m = MATERIALS[mat]
    h = 2 * a / I
    tau = m['st'] * h
    P = cp_matrix(I, tau)
    # Sig_t phi_j = sum_i P_ij (Sig_s + nuSig_f/k) phi_i   (equal volumes)
    A = m['st'] * np.eye(I) - m['ss'] * P.T
    F = m['nu'] * m['sf'] * P.T
    lam, vec = np.linalg.eig(np.linalg.solve(A, F))
    j = np.argmax(lam.real)
    phi = np.abs(vec[:, j].real)
    escape = 1.0 - P.sum(axis=1)                     # first-flight escape probability
    return lam.real[j], phi / phi.max(), escape, sorted(lam.real, reverse=True)[:3]


if __name__ == '__main__':
    DEFAULT_ARGS = '2.872934 Ua 200'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    a, mat, I = float(sys.argv[1]), sys.argv[2], int(sys.argv[3])
    k, phi, esc, top = keff(a, mat, I)
    print(f"CP slab a={a} {mat} regions={I}: k_eff = {k:.8f}   k1/k0 = {top[1]/top[0]:.5f}")
