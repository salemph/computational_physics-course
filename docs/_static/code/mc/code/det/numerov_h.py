#!/usr/bin/env python3
"""numerov_h.py -- hydrogen radial equation by Numerov shooting (Appendix B).

u'' = f(r) u ,  f(r) = l(l+1)/r^2 - 2/r - 2E   (atomic units)
Numerov (local error O(h^6), global O(h^4)):
  u_{i+1} (1 - h^2 f_{i+1}/12) = 2 u_i (1 + 5 h^2 f_i/12) - u_{i-1} (1 - h^2 f_{i-1}/12)
Outward integration from u_0 = 0, u_1 = h^{l+1}(1 - h/(l+1)), keeping the finite
limit f(r)u(r) -> -2 (l = 0) at r = 0 in the first step; eigenvalue E_n found by bisection
on the node count of u on [0, R_max]  (n - l - 1 nodes inside, sign of u(R_max)).

usage: python3 numerov_h.py 0 60 6000
"""
import sys


def shoot(E, l, Rmax, N, start='series'):
    h = Rmax / N
    f = lambda r: l * (l + 1) / (r * r) - 2.0 / r - 2.0 * E
    u0 = 0.0
    u1 = h ** (l + 1) * (1.0 - h / (l + 1))     # series start u = r^{l+1}(1 - r/(l+1) + ...)
    g0 = -2.0 if l == 0 else 0.0                  # lim_{r->0} f(r) u(r)  (Coulomb singularity)
    if start == 'naive':                          # pitfall demo: ignore the singular limit
        u1, g0 = h ** (l + 1), 0.0
    f1 = f(h)
    nodes = 0
    for i in range(1, N):
        r2 = (i + 1) * h
        f2 = f(r2)
        f0 = f(i * h - h) if i > 1 else 0.0
        if i == 1:
            u2 = (2 * u1 * (1 + 5 * h * h * f1 / 12) + h * h * g0 / 12) / (1 - h * h * f2 / 12)
        else:
            u2 = (2 * u1 * (1 + 5 * h * h * f1 / 12) - u0 * (1 - h * h * f0 / 12)) / (1 - h * h * f2 / 12)
        if u2 * u1 < 0:
            nodes += 1
        u0, u1, f1 = u1, u2, f2
        if abs(u1) > 1e250:                # rescale to avoid overflow
            u0, u1 = u0 * 1e-250, u1 * 1e-250
    return nodes


def eigen(n, l, Rmax, N, start='series'):
    lo, hi = -1.0, -1e-6
    target = n - l - 1                     # bound state with n-l-1 interior nodes
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if shoot(mid, l, Rmax, N, start) > target:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


if __name__ == '__main__':
    DEFAULT_ARGS = '0 60 6000'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    l, Rmax, N = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    for n in range(l + 1, l + 4):
        E = eigen(n, l, Rmax, N)
        print(f"n={n} l={l}: E_Numerov = {E:.10f}  exact = {-0.5 / n**2:.10f}  err = {E + 0.5 / n**2:.3e}")
