#!/usr/bin/env python3
"""Exercise 1 of the Numerov course -- Order from two grids  (hbar = m = 1).

Self-contained solution program; run:  python3 ex01.py
Output: printed tables
"""
import numpy as np

def numerov(k2, p0, p1, h):
    c = 1.0 + h * h * k2 / 12.0
    p = np.zeros(len(k2), dtype=np.result_type(p0, p1, float))
    p[0], p[1] = p0, p1
    for n in range(1, len(k2) - 1):
        p[n + 1] = ((12.0 - 10.0 * c[n]) * p[n] - c[n - 1] * p[n - 1]) / c[n + 1]
    return p


def ex1():
    print("\n### Exercise 1: order from two grids (Problem 1, Part A)")
    k, X = 2.0, 10.0
    Ns = [25, 50, 100, 200, 400, 800, 1600, 3200, 6400, 12800]
    e = []
    for N in Ns:
        h = X / N; x = np.arange(N + 1) * h
        p = numerov(np.full(N + 1, k * k), 0.0, np.sin(k * h), h)
        e.append(np.max(np.abs(p - np.sin(k * x))))
    print(f"{'N -> 2N':>14} {'eps(h)':>10} {'eps(h/2)':>10} {'p':>6}")
    for i in range(len(Ns) - 1):
        print(f"{Ns[i]:6d}->{Ns[i+1]:6d} {e[i]:10.3e} {e[i+1]:10.3e} {np.log2(e[i]/e[i+1]):6.2f}")
    # round-off estimate: eps_mach * N^2 (second-order recursion)
    for N, ee in zip(Ns, e):
        print(f"N={N:6d}  error={ee:.2e}   truncation est. {e[3]*(200/N)**4:.2e}   roundoff est. eps*N^2={2.2e-16*N*N:.2e}")
    return Ns, e


if __name__ == "__main__":
    ex1()
