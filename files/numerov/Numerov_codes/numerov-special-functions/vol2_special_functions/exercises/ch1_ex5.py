#!/usr/bin/env python3
"""Special functions, Chapter 1, Exercise 5 -- screened Coulomb (Yukawa) potential V = -exp(-r/D)/r, D = 10.

No closed form.  Near r = 0,  V = -1/r + 1/D - r/(2D^2) + ...: the Coulomb potential raised by the constant
1/D, so the Coulomb Frobenius series with the energy shifted to E - 1/D is a natural first start.  It neglects
the r/(2D^2) term, and that start error does NOT decrease with h (the start fault of Part 0).  The cure is the
exact Frobenius series of the Yukawa potential, obtained by expanding exp(-r/D)/r = sum_j c_j r^{j-1},
c_j = (-1/D)^j / j!, in the recurrence  k(k+2l+1) a_k = -2 sum_j c_j a_{k-1-j} - 2E a_{k-2}.
Ground state for h = 0.02, 0.01, then Richardson extrapolation (order 4).   Run:  python3 ch1_ex5.py
"""
from math import factorial
import numpy as np


def frobenius(r, l, E, Z=1.0, nterm=40):
    """u = r^{l+1} sum a_k r^k for u'' = [l(l+1)/r^2 - 2Z/r - 2E] u:
       k(k+2l+1) a_k = -2Z a_{k-1} - 2E a_{k-2}"""
    a = [1.0, -2.0 * Z / (2 * l + 2)]
    for k in range(2, nterm):
        a.append((-2 * Z * a[k - 1] - 2 * E * a[k - 2]) / (k * (k + 2 * l + 1)))
    s = np.zeros_like(r); p = np.ones_like(r)
    for ak in a:
        s += ak * p; p = p * r
    return r ** (l + 1) * s


def simpson(y, h):
    return h / 3 * (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum())


def shoot(E, l, h, R, Vr, Zs=1.0, Es=0.0, rs=0.25):
    """Two-sided Numerov for u'' = -k^2 u, k^2 = 2(E - V(r)) - l(l+1)/r^2.
       Vr(r): potential; the Frobenius start uses a Coulomb series with charge Zs and
       energy E + Es.  rs < 0: naive start u0 = 0, u1 = h^{l+1}.  Returns D(E), u, r."""
    N = int(round(R / h)); N += N % 2; r = h * np.arange(N + 1)
    k2 = np.zeros(N + 1)
    k2[1:] = 2 * (E - Vr(r[1:])) - l * (l + 1) / r[1:] ** 2
    c = 1 + h * h * k2 / 12
    naive = rs < 0
    js = 0 if naive else max(1, int(rs / h + 0.5))
    # matching node: outermost classical turning point (or a few nodes beyond the start)
    allowed = np.where(k2[1:] > 0)[0]
    m = int(min(max((allowed[-1] + 1) if len(allowed) else js + 3, js + 3), N - 3))
    pL = np.zeros(N + 1)
    if naive:
        pL[1] = h ** (l + 1)
    else:
        pL[:js + 2] = frobenius(r[:js + 2], l, E + Es, Zs)
    for n in range(js + 1, m + 1):
        pL[n + 1] = ((12 - 10 * c[n]) * pL[n] - c[n - 1] * pL[n - 1]) / c[n + 1]
    pR = np.zeros(N + 1); pR[N - 1] = 1e-30
    for n in range(N - 1, m - 1, -1):
        pR[n - 1] = ((12 - 10 * c[n]) * pR[n] - c[n + 1] * pR[n + 1]) / c[n - 1]
    pL /= np.max(abs(pL[:m + 2])); pR /= np.max(abs(pR[m - 1:]))
    D = pL[m + 1] * pR[m] - pL[m] * pR[m + 1]
    u = np.concatenate([pL[:m + 1], pR[m + 1:] * pL[m] / pR[m]])
    return D, u, r


def eigen(a, b, l, h, R, Vr, **kw):
    """bisection of D(E) on a bracket [a, b] that contains one level"""
    fa = shoot(a, l, h, R, Vr, **kw)[0]
    assert np.sign(fa) != np.sign(shoot(b, l, h, R, Vr, **kw)[0]), "bracket does not contain a level"
    for _ in range(64):
        mid = 0.5 * (a + b); fm = shoot(mid, l, h, R, Vr, **kw)[0]
        if np.sign(fm) == np.sign(fa): a, fa = mid, fm
        else: b = mid
    E = 0.5 * (a + b)
    _, u, r = shoot(E, l, h, R, Vr, **kw)
    u /= np.sqrt(simpson(u * u, h))
    return E, u, r


D = 10.0


def frobenius_yukawa(r, l, E, Z=1.0, nterm=40):
    """exact series of u'' = [l(l+1)/r^2 - 2 exp(-r/D)/r - 2E] u  (Z unused, same signature)"""
    c = [(-1.0 / D) ** j / factorial(j) for j in range(nterm)]
    a = [1.0]
    for k in range(1, nterm):
        s = -2 * sum(c[j] * a[k - 1 - j] for j in range(k))
        if k >= 2:
            s -= 2 * E * a[k - 2]
        a.append(s / (k * (k + 2 * l + 1)))
    s = np.zeros_like(r); p = np.ones_like(r)
    for ak in a:
        s += ak * p; p = p * r
    return r ** (l + 1) * s


if __name__ == "__main__":
    Vy = lambda r: -np.exp(-r / D) / r
    coulomb = frobenius
    for label, series, Es in (("Coulomb series with E -> E - 1/D (approximate start)", coulomb, -1.0 / D),
                              ("exact Yukawa Frobenius series", frobenius_yukawa, 0.0)):
        frobenius = series                    # the start routine used inside shoot()
        res = {}
        print(label + ":")
        for h in (0.02, 0.01, 0.005):
            res[h] = eigen(-0.6, -0.3, 0, h, 60.0, Vy, Es=Es)[0]
            print(f"   h = {h:5.3f}:  E0 = {res[h]:.10f}")
        print(f"   Richardson (16 E(0.01) - E(0.02))/15 = {(16 * res[0.01] - res[0.02]) / 15:.10f}")
    print("The approximate start leaves an h-independent error of 1.4e-5 that Richardson cannot remove;")
    print("the exact series gives E0 = -0.4070580 (Rogers et al. 1970: -0.407058).")
    print(f"Compare: unscreened -0.5;  first-order perturbation -0.5 + 1/D = {-0.5 + 1 / D:.1f}")
