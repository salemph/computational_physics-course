#!/usr/bin/env python3
"""Special functions, Chapter 4, Exercise 3 -- finite spherical well (deuteron model), l = 0.

V = -V0 for r < 1, 0 outside, V0 = 20 (hbar = m = 1).  u = rR:  inside u = sin(qr), outside u = e^{-kappa r};
matching u'/u at r = 1 gives  q cot q = -kappa,  q = sqrt(2(V0 - |E|)), kappa = sqrt(2|E|).
Numerov: outward from r = 0, inward from r = R; the inward integration crosses the step of V at r = 1 (a grid
node) with the discontinuity treatment of the first course (Problem 2): one-sided V in the neighbouring
stencils and the jump term -h^3/12 [k^2] u' at the edge node.   Run:  python3 ch4_ex3.py
"""
import numpy as np
from scipy.optimize import brentq

V0, RBOX = 20.0, 10.0


def exact_levels():
    f = lambda E: np.sqrt(2 * (V0 + E)) / np.tan(np.sqrt(2 * (V0 + E))) + np.sqrt(-2 * E)
    Eg = np.linspace(-V0 + 1e-9, -1e-9, 200001)
    with np.errstate(all="ignore"):
        v = f(Eg)
    out = []
    for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]:
        if abs(v[i]) < 50 and abs(v[i + 1]) < 50:
            out.append(brentq(f, Eg[i], Eg[i + 1], xtol=1e-15))
    return out


def D(E, h, corrected=True):
    N = int(round(RBOX / h)); r = h * np.arange(N + 1)
    e = int(round(1.0 / h))                                  # edge node r = 1
    V = np.where(r < 1, -V0, 0.0); V[e] = -V0 / 2             # mean value at the edge node
    c = 1 + h * h * 2 * (E - V) / 12
    m = e // 2                                                # match inside the well (allowed region)
    pL = np.zeros(N + 1); pL[1] = h
    for n in range(1, m + 1):
        pL[n + 1] = ((12 - 10 * c[n]) * pL[n] - c[n - 1] * pL[n - 1]) / c[n + 1]
    pR = np.zeros(N + 1); pR[N - 1] = 1e-30
    for n in range(N - 1, m - 1, -1):
        cp, cm = c[n + 1], c[n - 1]
        if corrected and n != e:
            if n + 1 == e: cp = 1 + h * h * 2 * (E - V[n]) / 12   # one-sided V seen from this stencil
            if n - 1 == e: cm = 1 + h * h * 2 * (E - V[n]) / 12
        rhs = (12 - 10 * c[n]) * pR[n] - cp * pR[n + 1]
        if corrected and n == e:
            jump = 2 * (E - 0.0) - 2 * (E + V0)                  # k^2(1+) - k^2(1-)
            du = (-3 * pR[n] + 4 * pR[n + 1] - pR[n + 2]) / (2 * h)
            rhs += -h ** 3 / 12 * jump * du
        pR[n - 1] = rhs / cm
    pL /= np.max(abs(pL[:m + 2])); pR /= np.max(abs(pR[m - 1:]))
    return pL[m + 1] * pR[m] - pL[m] * pR[m + 1]


if __name__ == "__main__":
    ex = exact_levels()
    print("exact bound states (q cot q = -kappa):", "  ".join(f"{E:.7f}" for E in ex))
    for E in ex:
        q, k = np.sqrt(2 * (V0 + E)), np.sqrt(-2 * E)
        print(f"   E = {E:.10f}:  q cot q = {q / np.tan(q):.10f},  -kappa = {-k:.10f}")
    print(f"{'h':>8} " + " ".join(f"{'|dE| level ' + str(i + 1) + ' (naive)':>24} {'(corrected)':>12}" for i in range(len(ex))))
    for h in (0.04, 0.02, 0.01, 0.005, 0.0025):
        row = []
        for E0 in ex:
            for corr in (False, True):
                E = brentq(lambda E: D(E, h, corr), E0 - 0.3, E0 + 0.3, xtol=1e-14)
                row.append(abs(E - E0))
        print(f"{h:8.4f} " + " ".join(f"{row[2 * i]:24.2e} {row[2 * i + 1]:12.2e}" for i in range(len(ex))))
    print("Naive (edge on a node, V0/2): second order; with the jump correction: fourth order.")
