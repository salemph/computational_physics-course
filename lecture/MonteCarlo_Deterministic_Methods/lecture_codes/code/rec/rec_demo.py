#!/usr/bin/env python3
"""rec_demo.py -- recurrence relations in Monte Carlo and deterministic transport (Chapter 3).

modes
  legendre x t lmax   : forward recurrence (l+1)P_{l+1} = (2l+1) x P_l - l P_{l-1}   (DLMF 18.9.1),
                        verified against the generating function (1-2xt+t^2)^{-1/2} (DLMF 18.12.11)
  expint   x nmax     : E_{n+1}(x) = (e^{-x} - x E_n(x))/n   (DLMF 8.19.12) run FORWARD from E_1
                        and BACKWARD from E_nmax; shows which direction is stable
  skip     k          : LCG skip-ahead  x_{n+k} = g^k x_n mod 2^48 by binary powering,
                        checked against k single steps
  neumann  T c N R    : transmission of a normally incident beam through a slab, split by the
                        number of collisions n: Monte Carlo tally T_n versus the deterministic
                        collision-probability (Neumann-series) recurrence f_{n+1} = c P^T f_n
usage: python3 rec_demo.py neumann 2.0 0.9 200000 200
"""
import math
import sys
import os
_LEC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # lecture_codes/ (portable, no absolute paths)
sys.path.insert(0, os.path.join(_LEC, 'code/mc'))
from rng import LCG48, G, M24, M48


# ------------------------------------------------------------------ Legendre
def legendre_forward(x, lmax):
    P = [1.0, x]
    for l in range(1, lmax):
        P.append(((2 * l + 1) * x * P[l] - l * P[l - 1]) / (l + 1))
    return P


# ------------------------------------------------------------------ exponential integrals
def expint_E1(x):
    """E_1(x): power series for x <= 1, continued fraction (modified Lentz) otherwise."""
    if x <= 1.0:
        s, term, k = 0.0, 1.0, 0
        while True:
            k += 1
            term *= -x / k
            d = -term / k
            s += d
            if abs(d) < 1e-17 * abs(s):
                break
        return -0.5772156649015329 - math.log(x) + s
    b = x + 1.0
    c = 1e300
    d = 1.0 / b
    h = d
    for i in range(1, 500):
        an = -i * i
        b += 2.0
        d = 1.0 / (an * d + b)
        c = b + an / c
        de = c * d
        h *= de
        if abs(de - 1.0) < 1e-16:
            break
    return h * math.exp(-x)


def expint_forward(x, nmax):
    E = [0.0, expint_E1(x)]
    for n in range(1, nmax):
        E.append((math.exp(-x) - x * E[n]) / n)
    return E          # E[n] = E_n(x), n = 1..nmax


def expint_backward(x, nmax, start):
    """Backward recurrence E_n = (e^{-x} - n E_{n+1})/x from a given E_nmax."""
    E = [0.0] * (nmax + 1)
    E[nmax] = start
    for n in range(nmax - 1, 0, -1):
        E[n] = (math.exp(-x) - n * E[n + 1]) / x
    return E


# ------------------------------------------------------------------ LCG skip-ahead
def mulmod48(a, b):
    """(a*b) mod 2^48 with 24-bit splitting: identical to the Fortran version."""
    a_hi, a_lo = a >> 24, a & 0xFFFFFF
    b_hi, b_lo = b >> 24, b & 0xFFFFFF
    mid = (a_hi * b_lo + a_lo * b_hi) % M24
    return (a_lo * b_lo + mid * M24) % M48


def skip_ahead(x, k):
    """x_{n+k} = g^k x_n mod 2^48, g^k by square-and-multiply: O(log k) operations."""
    gk, base = 1, G
    while k > 0:
        if k & 1:
            gk = mulmod48(gk, base)
        base = mulmod48(base, base)
        k >>= 1
    return mulmod48(gk, x)


# ------------------------------------------------------------------ Neumann series
def E3(x):
    E = expint_forward(x, 3) if x > 0 else None
    return 0.5 if x == 0 else E[3]


def cp_neumann(T, c, R, nmax):
    """Deterministic: T_n by the collision-probability recurrence (Sigma_t = 1)."""
    h = T / R
    # first-collision density of the uncollided beam in each region
    f = [math.exp(-i * h) - math.exp(-(i + 1) * h) for i in range(R)]
    Pii = 1.0 - (0.5 - E3(h)) / h
    Pij = {}
    for d in range(1, R):
        t = (d - 1) * h
        Pij[d] = (E3(t) - 2 * E3(t + h) + E3(t + 2 * h)) / (2 * h)
    # probability that a neutron born uniformly/isotropically in region i escapes through x = T
    PR = [(E3((R - 1 - i) * h) - E3((R - i) * h)) / (2 * h) for i in range(R)]
    Tn = [math.exp(-T)]
    for n in range(1, nmax + 1):
        e = [c * fi for fi in f]                       # emission after the n-th collision
        Tn.append(sum(ei * PR[i] for i, ei in enumerate(e)))
        f = [e[j] * Pii + sum(e[i] * Pij[abs(i - j)] for i in range(R) if i != j) for j in range(R)]
    return Tn


def mc_neumann(T, c, N, nmax, seed=13579):
    """Monte Carlo: tally transmission according to the number of collisions suffered."""
    r = LCG48(seed)
    Tn = [0.0] * (nmax + 1)
    for _ in range(N):
        x, mu, n = 0.0, 1.0, 0
        while True:
            x += -math.log(r.next()) * mu
            if x >= T:
                if n <= nmax:
                    Tn[n] += 1.0
                break
            if x <= 0.0:
                break
            if r.next() >= c:
                break
            n += 1
            mu = 2.0 * r.next() - 1.0
    return [v / N for v in Tn]


if __name__ == '__main__':
    DEFAULT_ARGS = 'neumann 2.0 0.9 200000 200'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    mode = sys.argv[1]
    if mode == 'legendre':
        x, t, lmax = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
        P = legendre_forward(x, lmax)
        s = sum(P[l] * t ** l for l in range(lmax + 1))
        exact = 1.0 / math.sqrt(1 - 2 * x * t + t * t)
        print(f"x={x} t={t} lmax={lmax}: sum P_l t^l = {s:.15f}  generating fn = {exact:.15f}  "
              f"diff = {s - exact:.2e}   P_{lmax}({x}) = {P[lmax]:.15e}")
    elif mode == 'expint':
        x, nmax = float(sys.argv[2]), int(sys.argv[3])
        Ef = expint_forward(x, nmax)
        Eb = expint_backward(x, nmax, Ef[nmax] * (1 + 1e-10))     # start perturbed by 1e-10
        print(f"x = {x}:  n   E_n forward            E_n backward (start error 1e-10)   rel. diff")
        for n in (1, 2, 3, 5, 10, 15, 20, 25, 30):
            if n <= nmax:
                print(f"      {n:3d}  {Ef[n]:.15e}  {Eb[n]: .15e}  {abs(Eb[n] - Ef[n]) / Ef[n]:.2e}")
    elif mode == 'skip':
        k = int(sys.argv[2])
        x0 = 19073486328125
        xs = x0
        for _ in range(k):
            xs = mulmod48(G, xs)
        print(f"k={k}: stepping -> {xs}   skip-ahead -> {skip_ahead(x0, k)}   "
              f"jump 10^12 -> {skip_ahead(x0, 10**12)}")
    elif mode == 'neumann':
        T, c, N, R = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
        nmax = 10
        Td = cp_neumann(T, c, R, nmax)
        Tm = mc_neumann(T, c, N, nmax)
        print(f"T={T} c={c}: n   T_n (Monte Carlo)   +/-        T_n (CP recurrence, {R} regions)")
        for n in range(nmax + 1):
            sd = math.sqrt(Tm[n] * (1 - Tm[n]) / N)
            print(f"           {n:2d}  {Tm[n]:.6f}      {sd:.6f}   {Td[n]:.6f}")
        print(f"     sum   {sum(Tm):.6f}                 {sum(Td):.6f}")
