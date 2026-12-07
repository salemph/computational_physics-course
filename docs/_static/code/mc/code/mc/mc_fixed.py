#!/usr/bin/env python3
"""mc_fixed.py -- fixed-source Monte Carlo: beam transmission through a slab.

A unit beam strikes a homogeneous slab 0 < x < T normally (mu = 1).
Units: Sig_t = 1 (distances in mean free paths), scattering ratio c.
Tallies: transmission probability Tr and reflection probability Rf.

mode 'analog'  : survive a collision with probability c (one xi).
mode 'implicit': implicit capture (survival biasing): w <- c*w at every
                 collision, Russian roulette when w < W_LOW
                 (Lewis & Miller Sec. 7-6; Lux & Koblinger Ch. 6).
Exact check for c = 0:  Tr = exp(-T).

usage: python3 mc_fixed.py 2.0 0.9 100000 analog
"""
import math
import sys
from rng import LCG48

W_LOW, W_SURV = 0.1, 0.5


def run(T, c, N, mode='analog', seed=987654321):
    r = LCG48(seed)
    s1t = s2t = s1r = s2r = 0.0
    for _ in range(N):
        x, mu, w = 0.0, 1.0, 1.0
        tr = rf = 0.0
        while True:
            s = -math.log(r.next())
            xn = x + s * mu
            if xn >= T:
                tr = w
                break
            if xn <= 0.0:
                rf = w
                break
            x = xn
            if mode == 'analog':
                if r.next() >= c:
                    break                       # absorbed
            else:
                w *= c                          # survival biasing
                if w < W_LOW:                   # Russian roulette
                    if r.next() < w / W_SURV:
                        w = W_SURV
                    else:
                        break
            mu = 2.0 * r.next() - 1.0           # isotropic scattering
        s1t += tr; s2t += tr * tr
        s1r += rf; s2r += rf * rf
    mt, mr = s1t / N, s1r / N
    st = math.sqrt(max(0.0, (s2t / N - mt * mt) / (N - 1)))
    sr = math.sqrt(max(0.0, (s2r / N - mr * mr) / (N - 1)))
    return mt, st, mr, sr


if __name__ == '__main__':
    DEFAULT_ARGS = '2.0 0.9 100000 analog'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    T, c, N = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    mode = sys.argv[4] if len(sys.argv) > 4 else 'analog'
    mt, st, mr, sr = run(T, c, N, mode)
    print(f"T={T} c={c} N={N} mode={mode}")
    print(f"transmission = {mt:.6f} +/- {st:.6f}")
    print(f"reflection   = {mr:.6f} +/- {sr:.6f}")
    if c == 0.0:
        print(f"exact Tr     = {math.exp(-T):.6f}")
