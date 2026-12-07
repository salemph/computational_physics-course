#!/usr/bin/env python3
"""Special functions, Chapter 2, Exercise 5 -- the m = 0 start fault of the angular equation.

For m = 0 the regular solution of u'' + [lambda + 1/4 + (1/4 - m^2)/sin^2 t] u = 0 behaves as t^{1/2}
and the irregular one as t^{1/2} ln t.  Starting Numerov at the first grid nodes makes an h-independent
relative defect delta, and the contamination by the irregular solution is ~ delta / |ln h|: the
eigenvalue error does not tend to zero.  Starting from the Frobenius series at a fixed theta_s cures it.
Run:  python3 ch2_ex5.py
"""
import numpy as np

INV_SIN2 = [1.0, 1 / 3, 1 / 15, 2 / 189, 1 / 675, 2 / 10395, 1382 / 58046625, 4 / 1403325]


def frobenius(t, m, lam, nterm=24):
    """u = t^{m+1/2} sum a_k t^{2k}:  2k(2k+2m) a_k = -(1/4-m^2) sum_{j>=1} b_j a_{k-j} - (lam+1/4) a_{k-1}"""
    q = 0.25 - m * m; L = lam + 0.25
    b = INV_SIN2 + [0.0] * nterm
    a = [1.0]
    for k in range(1, nterm):
        s = -L * a[k - 1] - q * sum(b[j] * a[k - j] for j in range(1, k + 1))
        a.append(s / (2 * k * (2 * k + 2 * m)))
    t = np.asarray(t, float)
    return t ** (m + 0.5) * sum(ak * t ** (2 * k) for k, ak in enumerate(a))


def shoot(lam, m, N, ts):
    h = np.pi / N; t = h * np.arange(N + 1)
    k2 = np.zeros(N + 1)
    k2[1:N] = lam + 0.25 + (0.25 - m * m) / np.sin(t[1:N]) ** 2
    c = 1 + h * h * k2 / 12
    js = max(1, int(ts / h + 0.5)); M = N // 2
    pL = np.zeros(N + 1); pL[:js + 2] = frobenius(t[:js + 2], m, lam)
    for n in range(js + 1, M + 1):
        pL[n + 1] = ((12 - 10 * c[n]) * pL[n] - c[n - 1] * pL[n - 1]) / c[n + 1]
    pR = np.zeros(N + 1); pR[N - js - 1:] = frobenius(np.maximum(np.pi - t[N - js - 1:], 0.0), m, lam)
    for n in range(N - js - 1, M - 1, -1):
        pR[n - 1] = ((12 - 10 * c[n]) * pR[n] - c[n + 1] * pR[n + 1]) / c[n - 1]
    pL /= np.max(abs(pL[:M + 2])); pR /= np.max(abs(pR[M - 1:]))
    return pL[M + 1] * pR[M] - pL[M] * pR[M + 1]


def eigen(l, m, N, ts):
    a, b = l * (l + 1) - l - 0.5, l * (l + 1) + l + 1.5
    fa = shoot(a, m, N, ts)
    for _ in range(64):
        mid = 0.5 * (a + b); fm = shoot(mid, m, N, ts)
        if np.sign(fm) == np.sign(fa): a, fa = mid, fm
        else: b = mid
    return 0.5 * (a + b)


if __name__ == "__main__":
    l = 2
    print(f"|lambda - l(l+1)| for l = {l}:")
    print(f"{'N':>5} {'h':>8} {'m=0 first nodes':>16} {'m=0 ts=0.4':>11} {'m=1 first nodes':>16} {'m=1 ts=0.4':>11}")
    for N in (20, 40, 80, 160, 320, 640):
        row = [abs(eigen(l, m, N, ts) - l * (l + 1)) for m in (0, 1) for ts in (0.0, 0.4)]
        print(f"{N:5d} {np.pi / N:8.4f} {row[0]:16.2e} {row[1]:11.2e} {row[2]:16.2e} {row[3]:11.2e}")
    print("m = 0, first nodes: the error settles at a constant (~1.7e-2) -- converged in h and wrong;")
    print("m = 1, first nodes: order 2 (ratio of regular to irregular solution ~ h^2); Frobenius start: order 4.")
    h = 1e-3
    print(f"ratio regular/irregular at t = h = {h}: m=0 -> 1/|ln h| = {1 / abs(np.log(h)):.3f};  m=1 -> h^2 = {h * h:.0e}")
