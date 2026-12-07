#!/usr/bin/env python3
"""Special functions, Chapter 1, Exercise 6 -- why the naive start u0 = 0, u1 = h^{l+1} loses order.

(a) The Numerov start needs c_0 u_0 = lim_{r->0} (u + h^2 k^2 u / 12).  With u ~ r^{l+1}(1 - r/(l+1) + ...):
    l = 0:  k^2 u -> 2Z u'(0) = 2Z          (finite, but the naive start uses 0)
    l = 1:  k^2 u -> -l(l+1) a = -2a        (u = a r^2 + ...)
    l >= 2: k^2 u -> 0                       (the naive start is harmless)
(b) Measured orders of the eigenvalue error for 1s, 2p, 3d with the naive and the Frobenius start.
Run:  python3 ch1_ex6.py
"""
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


if __name__ == "__main__":
    print("(a) lim k^2 u at r -> 0, evaluated on the Frobenius series at E = -1/2n^2, Z = 1:")
    for l, n in ((0, 1), (1, 2), (2, 3)):
        E = -0.5 / n ** 2
        for rr in (1e-2, 1e-3, 1e-4):
            r = np.array([rr])
            u = frobenius(r, l, E)
            k2u = (2 * E + 2 / r - l * (l + 1) / r ** 2) * u
            print(f"   l={l}  r={rr:.0e}:  k^2 u = {k2u[0]: .6f}")
    print("   -> 2Z = 2 for l = 0, -2a = -2 for l = 1 (a = 1), 0 for l = 2")
    print("(b) eigenvalue error and observed order (successive halvings of h):")
    Vc = lambda r: -1.0 / r
    hs = [0.08, 0.04, 0.02, 0.01]
    for n, l in ((1, 0), (2, 1), (3, 2)):
        Ex = -0.5 / n ** 2
        for lab, rs in (("naive", -1.0), ("Frobenius", 0.25)):
            err = [abs(eigen(1.25 * Ex, 0.75 * Ex, l, h, 40.0 * n, Vc, rs=rs)[0] - Ex) for h in hs]
            orders = [np.log2(err[i] / err[i + 1]) for i in range(len(hs) - 1)]
            print(f"   n={n} l={l} {lab:>9}: errors " + " ".join(f"{e:.2e}" for e in err)
                  + "   orders " + " ".join(f"{p:.2f}" for p in orders))
    print("   Expected: naive start order 2 (s) and 3 (p), 4 for d; the Frobenius start gives 4 for all l.")
