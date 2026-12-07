#!/usr/bin/env python3
"""diff1d.py -- one-group diffusion k-eigenvalue, slab or sphere, finite volume.

  -1/r^m d/dr ( r^m D dphi/dr ) + Sig_a phi = (1/k) nu Sig_f phi ,
  m = 0 (slab, symmetry at r = 0) or m = 2 (sphere),
  Marshak vacuum condition  phi/2 + D dphi/dr = 0  at the outer surface.

Exact eigenvalue of this *diffusion* model (reference for the discretisation):
  slab   : phi = cos(Bx),     tan(B a) = 1/(2 D B)
  sphere : phi = sin(Br)/r,   1 - B R cot(B R) = R/(2D)
  k = nu Sig_f / (Sig_a + D B^2)        (Duderstadt & Hamilton 1976, Ch. 5)

Eigen-spectrum (Python only): all k_n from the generalised eigenproblem
  A phi = (1/k) F phi  -> dominance ratio k_1/k_0 governs power-iteration speed.

usage: python3 diff1d.py slab 2.256751 PUb 400
       python3 diff1d.py sphere 7.428998 Ua 400
"""
import math
import sys

MATERIALS = {   # Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)
    'PUa': dict(nu=3.24, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
    'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
    'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
    'Ub':  dict(nu=2.797101, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
}

SIG_T = SIG_F = SIG_A = D = NU = None


def set_material(name):
    global SIG_T, SIG_F, SIG_A, D, NU
    m = MATERIALS[name]
    SIG_T, SIG_F, SIG_A, NU = m['st'], m['sf'], m['sf'] + m['sc'], m['nu']
    D = 1.0 / (3.0 * SIG_T)
    return NU


def thomas(a, b, c, d):
    n = len(d)
    cp, dp = [0.0] * n, [0.0] * n
    cp[0], dp[0] = c[0] / b[0], d[0] / b[0]
    for i in range(1, n):
        m = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / m
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x = [0.0] * n
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def build(geom, R, nx):
    h = R / nx
    m = 0 if geom == 'slab' else 2
    re = [i * h for i in range(nx + 1)]
    area = [r ** m for r in re]                                  # (4 pi dropped)
    vol = [(re[i + 1] ** (m + 1) - re[i] ** (m + 1)) / (m + 1) for i in range(nx)]
    a, b, c = [0.0] * nx, [0.0] * nx, [0.0] * nx
    for i in range(nx):
        b[i] = SIG_A * vol[i]
        if i > 0:
            t = D * area[i] / h
            a[i] = -t
            b[i] += t
        if i < nx - 1:
            t = D * area[i + 1] / h
            c[i] = -t
            b[i] += t
    # Marshak vacuum: J = phi_s/2, phi_s from half-cell gradient
    g = (2.0 * D / h) * 0.5 / (0.5 + 2.0 * D / h)
    b[-1] += g * area[nx]
    return a, b, c, vol, h


def power(geom, R, nu, nx, tol=1e-12):
    a, b, c, vol, h = build(geom, R, nx)
    phi = [1.0] * nx
    k = 1.0
    for it in range(1, 100000):
        src = [nu * SIG_F * phi[i] * vol[i] / k for i in range(nx)]
        phin = thomas(a, b, c, src)
        fo = sum(nu * SIG_F * phi[i] * vol[i] for i in range(nx))
        fn = sum(nu * SIG_F * phin[i] * vol[i] for i in range(nx))
        kn = k * fn / fo
        if abs(kn - k) < tol:
            k, phi = kn, phin
            break
        k, phi = kn, phin
    return k, phi, it


def exact(geom, R, nu):
    if geom == 'slab':
        f = lambda B: math.tan(B * R) - 1.0 / (2 * D * B)
        lo, hi = 1e-9, math.pi / (2 * R) - 1e-12
    else:
        f = lambda B: 1.0 - B * R / math.tan(B * R) - R / (2 * D)
        lo, hi = 1e-9, math.pi / R - 1e-12
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    B = 0.5 * (lo + hi)
    return nu * SIG_F / (SIG_A + D * B * B), B


def spectrum(geom, R, nu, nx, nmodes=4):
    import numpy as np
    a, b, c, vol, h = build(geom, R, nx)
    A = np.diag(b) + np.diag(a[1:], -1) + np.diag(c[:-1], 1)
    F = np.diag([nu * SIG_F * v for v in vol])
    lam, vec = np.linalg.eig(np.linalg.solve(A, F))
    idx = np.argsort(-lam.real)
    return lam.real[idx][:nmodes], vec.real[:, idx][:, :nmodes]


if __name__ == '__main__':
    DEFAULT_ARGS = 'sphere 7.428998 Ua 400'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    geom, R, mat, nx = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    nu = set_material(mat)
    k, phi, it = power(geom, R, nu, nx)
    ke, B = exact(geom, R, nu)
    print(f"{geom} R={R} mat={mat} cells={nx}: k_FV = {k:.8f}  k_exact(diffusion) = {ke:.8f}"
          f"  B = {B:.6f}  power its = {it}")
