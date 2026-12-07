#!/usr/bin/env python3
"""mc_keff.py -- analog one-group Monte Carlo k-eigenvalue (power iteration).

Geometry : bare slab  -a < x < a   (geom='slab')
           bare sphere r < R       (geom='sphere')
Physics  : one energy group, isotropic scattering, nu neutrons per fission.
Estimator: collision estimator  k = (1/N) * sum_collisions nu*Sig_f/Sig_t .

Algorithm (Lewis & Miller 1984, Sec. 7-8; Kalos & Whitlock 2008, Ch. 6):
  1. N source sites (generation 0) sampled uniformly in the body.
  2. Each neutron is tracked: free flight s = -ln(xi)/Sig_t, test leakage,
     collide: scatter / fission / capture chosen with one random number.
  3. Fission sites (int(nu/k + xi) per fission) form the next generation.
  4. Bank is renormalised to N by sampling with replacement.
  5. Skip n_inactive generations (source convergence), average the rest.

The random-number consumption order is identical to mc_keff.f90, so the
two programs reproduce each other's tallies.

usage: python3 mc_keff.py slab 2.256751 PUb 2000 50 250
       (geom, size[cm], material PUa|PUb|Ua|Ub, N per generation, inactive, active)
"""
import math
import sys
from rng import LCG48

MATERIALS = {   # Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)
    'PUa': dict(nu=3.24, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
    'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
    'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
    'Ub':  dict(nu=2.797101, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
}


GEN_FLUX = []      # per-generation flux tallies (for correlation studies)


def run(geom, size, mat, N, n_inact, n_act, nbins=20, seed=1234567,
        start='uniform', verbose=False):
    m_ = MATERIALS[mat]
    nu, SIG_T, SIG_F, SIG_S = m_['nu'], m_['st'], m_['sf'], m_['ss']
    GEN_FLUX.clear()
    r = LCG48(seed)
    p_s = SIG_S / SIG_T
    p_f = (SIG_S + SIG_F) / SIG_T
    k_coll_per = nu * SIG_F / SIG_T
    a = size

    def iso_dir():
        mu = 2.0 * r.next() - 1.0
        if geom == 'slab':
            return (mu,)
        phi = 2.0 * math.pi * r.next()
        st = math.sqrt(max(0.0, 1.0 - mu * mu))
        return (st * math.cos(phi), st * math.sin(phi), mu)

    def bin_of(p):
        if geom == 'slab':
            return min(nbins - 1, int((p[0] + a) / (2 * a) * nbins))
        rr = math.sqrt(p[0]**2 + p[1]**2 + p[2]**2)
        return min(nbins - 1, int(rr / a * nbins))

    # ---- initial source -------------------------------------------------
    bank = []
    for _ in range(N):
        if geom == 'slab':
            x = a * (2.0 * r.next() - 1.0) if start == 'uniform' else 0.98 * a
            bank.append((x,))
        else:
            rr = a * r.next() ** (1.0 / 3.0)
            u = iso_dir()
            bank.append((rr * u[0], rr * u[1], rr * u[2]))

    k_prev = 1.0
    ks, Hs = [], []
    flux = [0.0] * nbins
    for gen in range(n_inact + n_act):
        new_bank = []
        k_sum = 0.0
        gflux = [0.0] * nbins
        for site in bank:
            p = list(site)
            u = iso_dir()
            while True:
                s = -math.log(r.next()) / SIG_T
                if geom == 'slab':
                    db = (a - p[0]) / u[0] if u[0] > 0 else (
                        (-a - p[0]) / u[0] if u[0] < 0 else 1e30)
                else:
                    b = p[0]*u[0] + p[1]*u[1] + p[2]*u[2]
                    c = p[0]**2 + p[1]**2 + p[2]**2 - a * a
                    db = -b + math.sqrt(max(0.0, b * b - c))
                if s >= db:
                    break                                   # leakage
                for i in range(len(p)):
                    p[i] += s * u[i]
                k_sum += k_coll_per                         # collision estimator
                if gen >= n_inact:
                    b_ = bin_of(p)
                    flux[b_] += 1.0 / SIG_T                 # collision flux tally
                    gflux[b_] += 1.0 / SIG_T
                xi = r.next()
                if xi < p_s:                                # scatter
                    u = iso_dir()
                elif xi < p_f:                              # fission
                    nn = int(nu / k_prev + r.next())
                    for _ in range(nn):
                        new_bank.append(tuple(p))
                    break
                else:                                       # capture
                    break
        k_gen = k_sum / N
        if gen >= n_inact:
            GEN_FLUX.append([g_ / N for g_ in gflux])
        # Shannon entropy of the source (diagnostic of source convergence)
        cnt = [0] * nbins
        for st in bank:
            cnt[bin_of(st)] += 1
        H = -sum((c_ / N) * math.log2(c_ / N) for c_ in cnt if c_ > 0)
        ks.append(k_gen)
        Hs.append(H)
        if verbose:
            print(f"gen {gen:4d}  k = {k_gen:.6f}  H = {H:.4f}  bank = {len(new_bank)}")
        k_prev = k_gen
        # renormalise the bank to N sites
        M = len(new_bank)
        bank = [new_bank[int(r.next() * M)] for _ in range(N)]
    act = ks[n_inact:]
    mean = sum(act) / n_act
    var = sum((k - mean) ** 2 for k in act) / (n_act - 1)
    return mean, math.sqrt(var / n_act), ks, Hs, flux


if __name__ == '__main__':
    DEFAULT_ARGS = 'slab 2.256751 PUb 2000 50 250'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    geom = sys.argv[1]
    size = float(sys.argv[2]); mat = sys.argv[3]
    N, ni, na = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    mean, sd, ks, Hs, flux = run(geom, size, mat, N, ni, na)
    print(f"{geom}  size={size}  mat={mat}  N={N}  inactive={ni}  active={na}")
    print(f"k_eff = {mean:.6f} +/- {sd:.6f}")
    print("first gens k:", " ".join(f"{k:.6f}" for k in ks[:5]))
    tot = sum(flux)
    print("flux shape:", " ".join(f"{f / tot * len(flux):.4f}" for f in flux))
