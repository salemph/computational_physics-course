#!/usr/bin/env python3
"""fd_hydrogen.py -- hydrogen radial eigenproblem by second-order finite differences.

Atomic units.  u(r) = r R(r) satisfies (Griffiths 1995, Sec. 4.2)
   -1/2 u'' + [ l(l+1)/(2 r^2) - 1/r ] u = E u ,   u(0) = u(R_max) = 0.
Grid r_i = i h (i = 1..N), h = R_max/(N+1).  3-point Laplacian ->
symmetric tridiagonal matrix  H_ii = 1/h^2 + V_eff(r_i),  H_i,i+1 = -1/(2h^2).
Eigenvalues -> E_n ; eigenvectors -> u_n(r_i), normalised  h * sum u^2 = 1.

Exact:  E_n = -1/(2 n^2),
        R_nl = sqrt((2/n)^3 (n-l-1)!/(2n (n+l)!)) e^{-r/n} (2r/n)^l L^{(2l+1)}_{n-l-1}(2r/n)
        with generalised Laguerre polynomials (DLMF 18.5.12 / recurrence 18.9.13).

usage: python3 fd_hydrogen.py 0 60 2000      (l, R_max, N)
"""
import math
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal


def laguerre(n, alpha, x):
    """Generalised Laguerre L_n^(alpha)(x) by the three-term recurrence (DLMF 18.9.13)."""
    if n == 0:
        return np.ones_like(x)
    l0, l1 = np.ones_like(x), 1.0 + alpha - x
    for k in range(1, n):
        l0, l1 = l1, ((2 * k + alpha + 1 - x) * l1 - (k + alpha) * l0) / (k + 1)
    return l1


def u_exact(n, l, r):
    norm = math.sqrt((2.0 / n) ** 3 * math.factorial(n - l - 1) / (2 * n * math.factorial(n + l)))
    rho = 2.0 * r / n
    return r * norm * np.exp(-r / n) * rho ** l * laguerre(n - l - 1, 2 * l + 1, rho)


def solve(l, Rmax, N, nev=4):
    h = Rmax / (N + 1)
    r = h * np.arange(1, N + 1)
    d = 1.0 / h ** 2 + l * (l + 1) / (2 * r ** 2) - 1.0 / r
    e = -0.5 / h ** 2 * np.ones(N - 1)
    E, U = eigh_tridiagonal(d, e, select='i', select_range=(0, nev - 1))
    U = U / np.sqrt(h)                                   # h * sum u^2 = 1
    for j in range(nev):                                 # sign convention: u > 0 near origin
        if U[np.argmax(np.abs(U[: max(3, N // 50), j])), j] < 0:
            U[:, j] *= -1
    return r, h, E, U


if __name__ == '__main__':
    DEFAULT_ARGS = '0 60 2000'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    l, Rmax, N = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    r, h, E, U = solve(l, Rmax, N)
    print(f"l={l} R_max={Rmax} N={N} h={h:.5f}")
    for j, Ej in enumerate(E):
        n = j + l + 1
        ue = u_exact(n, l, r)
        print(f"n={n}: E_FD = {Ej:.8f}  exact = {-0.5 / n**2:.8f}  err = {Ej + 0.5 / n**2:.3e}"
              f"  norm = {h * np.sum(U[:, j]**2):.10f}  ||u-u_ex||_2 = {math.sqrt(h * np.sum((U[:, j] - ue)**2)):.3e}")
    O = h * U.T @ U
    print(f"max |<u_i|u_j>| (i != j) = {np.max(np.abs(O - np.diag(np.diag(O)))):.3e}")
