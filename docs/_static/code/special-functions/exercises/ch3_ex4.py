#!/usr/bin/env python3
"""Special functions, Chapter 3, Exercise 4 -- fault theory for m = 1 (circular well).

u = sqrt(r) R satisfies u'' + [2E - (m^2 - 1/4)/r^2] u = 0, with regular solution ~ r^{m+1/2} and irregular
~ r^{-m+1/2}.  The ratio regular/irregular at r = h is h^{2m} = h^2 for m = 1: an O(1) relative defect at the
first nodes contaminates the solution with amplitude ~ h^2 and the eigenvalue error is O(h^2).
Starting from the Frobenius series at a fixed r_s = 1/8 restores order 4.   Run:  python3 ch3_ex4.py
"""
import numpy as np
from scipy.special import jn_zeros


def frobenius(r, m, E, nterm=40):
    """u = r^{m+1/2} sum a_k r^{2k},  2k(2k+2m) a_k = -2E a_{k-1}"""
    r = np.asarray(r, float)
    s = np.zeros_like(r); a = 1.0; p = np.ones_like(r)
    for k in range(nterm):
        s += a * p
        a = -2 * E * a / ((2 * k + 2) * (2 * k + 2 + 2 * m)); p = p * r * r
    return r ** (m + 0.5) * s


def u_end(E, m, N, rs):
    h = 1.0 / N; r = h * np.arange(N + 1)
    k2 = np.zeros(N + 1); k2[1:] = 2 * E - (m * m - 0.25) / r[1:] ** 2
    c = 1 + h * h * k2 / 12
    js = max(1, int(rs / h + 0.5))
    u = np.zeros(N + 1); u[:js + 2] = frobenius(r[:js + 2], m, E)
    for n in range(js + 1, N):
        u[n + 1] = ((12 - 10 * c[n]) * u[n] - c[n - 1] * u[n - 1]) / c[n + 1]
    return u[-1]


def eigen(m, N, rs, Ex):
    a, b = 0.85 * Ex, 1.15 * Ex
    fa = u_end(a, m, N, rs)
    for _ in range(64):
        mid = 0.5 * (a + b); fm = u_end(mid, m, N, rs)
        if np.sign(fm) == np.sign(fa): a, fa = mid, fm
        else: b = mid
    return 0.5 * (a + b)


if __name__ == "__main__":
    m = 1
    Ex = jn_zeros(m, 1)[0] ** 2 / 2
    print(f"m = {m}, ground state E = j_(1,1)^2/2 = {Ex:.12f}")
    print(f"{'N':>5} {'first nodes':>12} {'order':>6} {'r_s = 1/8':>11} {'order':>6} {'h^2':>9}")
    prev = None
    for N in (20, 40, 80, 160, 320, 640):
        e1 = abs(eigen(m, N, 0.0, Ex) - Ex); e2 = abs(eigen(m, N, 0.125, Ex) - Ex)
        o1 = f"{np.log2(prev[0] / e1):6.2f}" if prev else "     -"
        o2 = f"{np.log2(prev[1] / e2):6.2f}" if prev else "     -"
        print(f"{N:5d} {e1:12.2e} {o1} {e2:11.2e} {o2} {(1 / N) ** 2:9.1e}")
        prev = (e1, e2)
