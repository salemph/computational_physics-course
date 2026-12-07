#!/usr/bin/env python3
"""conv_demo.py -- convergence theory in practice (Chapter 6).

modes
  coverage T c N R ref mode : R independent Monte Carlo replicas of the slab transmission problem
                              (N histories each; independent streams by LCG skip-ahead, Ch. 3).
                              Fraction of replicas whose +/-1 sigma and +/-2 sigma intervals contain
                              the reference value 'ref', mean relative error, mean variance of the
                              variance (VOV), fraction of replicas with zero score.
  stability T mu            : Lax equivalence demonstration for the streaming operator
                              mu dpsi/dx + psi = 0 on a slab of optical thickness T: exit flux by
                              explicit Euler, implicit Euler (step), diamond difference, exact.
usage: python3 conv_demo.py coverage 2.0 0.0 1000 1000 0.1353352832366127 analog
"""
import math
import sys
import os
_LEC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # lecture_codes/ (portable, no absolute paths)
sys.path.insert(0, os.path.join(_LEC, 'code/mc'))
sys.path.insert(0, os.path.join(_LEC, 'code/rec'))
from rng import LCG48
from rec_demo import skip_ahead

STRIDE = 10 ** 9           # random numbers reserved per replica


def replica(T, c, N, mode, seed):
    r = LCG48()
    r.x = seed
    s1 = s2 = s4 = 0.0
    scores = []
    for _ in range(N):
        x, mu, w, tr = 0.0, 1.0, 1.0, 0.0
        while True:
            x += -math.log(r.next()) * mu
            if x >= T:
                tr = w
                break
            if x <= 0.0:
                break
            if mode == 'analog':
                if r.next() >= c:
                    break
            else:
                w *= c
                if w < 0.1:
                    if r.next() < w / 0.5:
                        w = 0.5
                    else:
                        break
            mu = 2.0 * r.next() - 1.0
        scores.append(tr)
    m = sum(scores) / N
    d2 = sum((s - m) ** 2 for s in scores)
    d4 = sum((s - m) ** 4 for s in scores)
    sd = math.sqrt(d2 / N / (N - 1))
    vov = d4 / d2 ** 2 - 1.0 / N if d2 > 0 else float('nan')
    return m, sd, vov


def coverage(T, c, N, R, ref, mode):
    seed0 = 19073486328125
    in1 = in2 = zero = 0
    rel, vovs = [], []
    for k in range(R):
        m, sd, vov = replica(T, c, N, mode, skip_ahead(seed0, k * STRIDE))
        if sd == 0.0:
            zero += 1
        in1 += abs(m - ref) <= sd
        in2 += abs(m - ref) <= 2 * sd
        if m > 0:
            rel.append(sd / m)
        if vov == vov:
            vovs.append(vov)
    return in1 / R, in2 / R, (sum(rel) / len(rel) if rel else float('nan')), \
        (sum(vovs) / len(vovs) if vovs else float('nan')), zero / R


def stability(T, mu):
    exact = math.exp(-T / mu)
    rows = []
    for nx in (1, 2, 4, 8, 16, 32, 64, 128, 256):
        tau = T / nx
        r = tau / mu
        rows.append((nx, tau, (1 - r) ** nx, (1 / (1 + r)) ** nx, ((1 - r / 2) / (1 + r / 2)) ** nx))
    return exact, rows


if __name__ == '__main__':
    DEFAULT_ARGS = 'coverage 2.0 0.0 1000 1000 0.1353352832366127 analog'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    mode = sys.argv[1]
    if mode == 'coverage':
        T, c, N, R, ref, gm = (float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]),
                               int(sys.argv[5]), float(sys.argv[6]), sys.argv[7])
        f1, f2, rel, vov, z = coverage(T, c, N, R, ref, gm)
        print(f"T={T} c={c} N={N} R={R} {gm}: P(|err|<1s) = {f1:.3f}  P(|err|<2s) = {f2:.3f}  "
              f"mean rel.err = {rel:.4f}  mean VOV = {vov:.4f}  zero-score replicas = {z:.3f}")
    elif mode == 'stability':
        T, mu = float(sys.argv[2]), float(sys.argv[3])
        exact, rows = stability(T, mu)
        print(f"T={T} mu={mu}: exact exit flux = {exact:.6e}")
        print("   nx    tau      explicit Euler      implicit (step)     diamond difference")
        for nx, tau, ex, im, dd in rows:
            print(f"  {nx:4d}  {tau:7.4f}  {ex: .6e}  {im: .6e}  {dd: .6e}")
