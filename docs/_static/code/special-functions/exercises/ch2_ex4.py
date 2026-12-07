#!/usr/bin/env python3
"""Special functions, Chapter 2, Exercise 4 -- rotor in an electric field (Stark effect), m = 0.

    u'' + [lambda + 1/4 + 1/(4 sin^2 t) - beta cos t] u = 0,    u = sqrt(sin t) Theta.
(a) second-order perturbation theory: lambda_0 ~ -beta^2/6  (<0|cos|1>^2 = 1/3, level spacing 2);
(b) exact lambda_0 by diagonalising in the basis Pbar_l^0, <l|cos|l+1> = (l+1)/sqrt((2l+1)(2l+3));
(c) Numerov from both poles with the Frobenius start at theta_s = 0.4.  The series must include the
    expansion of cos t about each pole: cos t = +cos t' near t = 0 but -cos t' near t = pi (t' = pi - t).
    THE TRAP: a series that ignores the cos term gives a wrong value that does not improve as h -> 0.
Run:  python3 ch2_ex4.py
"""
from math import factorial
import numpy as np

INV_SIN2 = [1.0, 1 / 3, 1 / 15, 2 / 189, 1 / 675, 2 / 10395, 1382 / 58046625, 4 / 1403325]


def frobenius(t, lam, beta, nterm=30):
    """u = t^{1/2} sum a_k t^{2k} for u'' + [lam + 1/4 + 1/(4 sin^2 t) - beta cos t] u = 0  (m = 0):
       4k^2 a_k = -(lam + 1/4) a_{k-1} - 1/4 sum_{j>=1} b_j a_{k-j} + beta sum_{j>=0} g_j a_{k-1-j},
       1/sin^2 t = sum b_j t^{2j-2},  cos t = sum g_j t^{2j}"""
    b = INV_SIN2 + [0.0] * nterm
    g = [(-1) ** j / factorial(2 * j) for j in range(nterm)]
    a = [1.0]
    for k in range(1, nterm):
        s = -(lam + 0.25) * a[k - 1] - 0.25 * sum(b[j] * a[k - j] for j in range(1, k + 1)) \
            + beta * sum(g[j] * a[k - 1 - j] for j in range(k))
        a.append(s / (4 * k * k))
    t = np.asarray(t, float)
    return np.sqrt(t) * sum(ak * t ** (2 * k) for k, ak in enumerate(a))


def shoot(lam, beta, N, ts=0.4, trap=False):
    h = np.pi / N; t = h * np.arange(N + 1)
    k2 = np.zeros(N + 1)
    k2[1:N] = lam + 0.25 + 0.25 / np.sin(t[1:N]) ** 2 - beta * np.cos(t[1:N])
    c = 1 + h * h * k2 / 12
    js = max(1, int(ts / h + 0.5)); M = N // 2
    bl, br = (0.0, 0.0) if trap else (beta, -beta)           # cos t changes sign at the other pole
    pL = np.zeros(N + 1); pL[:js + 2] = frobenius(t[:js + 2], lam, bl)
    for n in range(js + 1, M + 1):
        pL[n + 1] = ((12 - 10 * c[n]) * pL[n] - c[n - 1] * pL[n - 1]) / c[n + 1]
    pR = np.zeros(N + 1); pR[N - js - 1:] = frobenius(np.maximum(np.pi - t[N - js - 1:], 0.0), lam, br)
    for n in range(N - js - 1, M - 1, -1):
        pR[n - 1] = ((12 - 10 * c[n]) * pR[n] - c[n + 1] * pR[n + 1]) / c[n - 1]
    pL /= np.max(abs(pL[:M + 2])); pR /= np.max(abs(pR[M - 1:]))
    return pL[M + 1] * pR[M] - pL[M] * pR[M + 1]


def numerov_lambda0(beta, N, trap=False):
    a, b = -1.0, 1.0                                         # contains only the ground state
    fa = shoot(a, beta, N, trap=trap)
    for _ in range(64):
        m = 0.5 * (a + b); fm = shoot(m, beta, N, trap=trap)
        if np.sign(fm) == np.sign(fa): a, fa = m, fm
        else: b = m
    return 0.5 * (a + b)


def basis_lambda0(beta, L=40):
    l = np.arange(L)
    H = np.diag(l * (l + 1.0))
    off = (l[:-1] + 1) / np.sqrt((2 * l[:-1] + 1) * (2 * l[:-1] + 3))
    H += beta * (np.diag(off, 1) + np.diag(off, -1))
    return np.linalg.eigvalsh(H)[0]


if __name__ == "__main__":
    for beta in (0.1, 1.0):
        print(f"beta = {beta}:  perturbation theory -beta^2/6 = {-beta ** 2 / 6:.10f}")
        print(f"   basis diagonalisation (l < 40)      = {basis_lambda0(beta):.10f}")
        for N in (200, 400, 800):
            print(f"   Numerov N = {N:4d}: correct series {numerov_lambda0(beta, N):.10f}"
                  f"   series without cos (trap) {numerov_lambda0(beta, N, trap=True):.10f}")
    print("The trap stays wrong by ~40% for every h: refining the grid does not reveal the error; only the series")
    print("that contains the whole potential (cos t, with its sign change at the second pole) is right.")
