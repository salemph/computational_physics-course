#!/usr/bin/env python3
"""vmc_h.py -- variational Monte Carlo for the hydrogen ground state.

Atomic units (hbar = m_e = e = 1): H = -1/2 nabla^2 - 1/r,  E_1 = -1/2 hartree.
Trial function  psi_a(r) = exp(-alpha r).
Local energy    E_L(r)   = (H psi)/psi = -alpha^2/2 + (alpha - 1)/r.
Exact variational energy E(alpha) = alpha^2/2 - alpha   (minimum -1/2 at alpha=1,
where psi_a is the exact eigenfunction and Var(E_L) = 0: zero-variance property).

Sampling of |psi|^2 by the Metropolis (M(RT)^2) algorithm
(Metropolis et al. 1953; Kalos & Whitlock 2008, Secs. 3.7 and 8.1):
  trial move  r' = r + delta*(xi - 1/2) in each Cartesian direction,
  accept with probability min(1, |psi(r')|^2 / |psi(r)|^2).
Errors from blocking (batch means) because successive samples are correlated.

usage: python3 vmc_h.py 0.9 1.0 200000 20000 50
       (alpha, step delta, n_steps, n_equil, n_blocks)
"""
import math
import sys
from rng import LCG48


def run(alpha, delta, n_steps, n_eq, n_blocks, seed=24680):
    r = LCG48(seed)
    x, y, z = 0.5, 0.5, 0.5
    rr = math.sqrt(x*x + y*y + z*z)
    acc = 0
    samples = []
    for step in range(n_eq + n_steps):
        xn = x + delta * (r.next() - 0.5)
        yn = y + delta * (r.next() - 0.5)
        zn = z + delta * (r.next() - 0.5)
        rn = math.sqrt(xn*xn + yn*yn + zn*zn)
        ratio = math.exp(-2.0 * alpha * (rn - rr))     # |psi(r')|^2/|psi(r)|^2
        if r.next() < ratio:
            x, y, z, rr = xn, yn, zn, rn
            if step >= n_eq:
                acc += 1
        if step >= n_eq:
            samples.append(-0.5 * alpha * alpha + (alpha - 1.0) / rr)
    n = len(samples)
    mean = sum(samples) / n
    var = sum((e - mean) ** 2 for e in samples) / (n - 1)
    bs = n // n_blocks
    bm = [sum(samples[i*bs:(i+1)*bs]) / bs for i in range(n_blocks)]
    bmean = sum(bm) / n_blocks
    berr = math.sqrt(sum((b - bmean) ** 2 for b in bm) / (n_blocks * (n_blocks - 1)))
    naive = math.sqrt(var / n)
    return mean, berr, naive, var, acc / n_steps, samples


if __name__ == '__main__':
    DEFAULT_ARGS = '0.9 1.0 200000 20000 50'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    alpha, delta = float(sys.argv[1]), float(sys.argv[2])
    ns, neq, nb = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    mean, berr, naive, var, acc, _ = run(alpha, delta, ns, neq, nb)
    print(f"alpha={alpha} delta={delta} steps={ns}")
    print(f"E_var   = {mean:.6f} +/- {berr:.6f} (blocking)   naive +/- {naive:.6f}")
    print(f"exact   = {alpha*alpha/2 - alpha:.6f}   Var(E_L) = {var:.6f}   acceptance = {acc:.3f}")
