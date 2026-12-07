#!/usr/bin/env python3
"""iter_demo.py -- iterative and recursive algorithms in both families (Chapter 5).

modes
  wielandt a ke_off      : one-group diffusion k-eigenvalue of a thick Ua slab (half-thickness a,
                           400 cells): plain power iteration versus Wielandt-shifted iteration
                              (A - F/k_e) phi^{n+1} = (1/k^n - 1/k_e) F phi^n ,  k_e = k^n + ke_off
  gmres L c N nx m       : S_N fixed-source slab (Sigma_t = 1, vacuum faces, uniform source):
                           source iteration versus restarted GMRES(m) on (I - K) phi = b,
                           K = transport sweep of the scattering source; counts sweeps
  autocorr alpha delta n : Metropolis chain of the hydrogen VMC (Chapter 1): normalised
                           autocorrelation, integrated autocorrelation time tau_int (Sokal window),
                           effective sample size and error
usage: python3 iter_demo.py gmres 100 0.999 8 1000 20
"""
import math
import sys
import os
_LEC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # lecture_codes/ (portable, no absolute paths)
sys.path.insert(0, os.path.join(_LEC, 'code/det'))
sys.path.insert(0, os.path.join(_LEC, 'code/mc'))
import diff1d
import sn_slab
from rng import LCG48


# ------------------------------------------------------------------ Wielandt shift
def thomas(a, b, c, d):
    return sn_slab.thomas(a, b, c, d)


def wielandt(a, ke_off, nx=400, tol=1e-10):
    diff1d.set_material('Ua')
    A_, B_, C_, vol, h = diff1d.build('slab', a, nx)
    nuSf = diff1d.NU * diff1d.SIG_F
    res = {}
    for mode in ('power', 'wielandt'):
        phi, k, it = [1.0] * nx, 1.0, 0
        hist = []
        while True:
            it += 1
            Fphi = [nuSf * phi[i] * vol[i] for i in range(nx)]
            if mode == 'power':
                psi = thomas(A_, B_, C_, [f / k for f in Fphi])
                kn = k * sum(nuSf * psi[i] * vol[i] for i in range(nx)) / sum(Fphi)
                s = sum(psi)
                phin = [v / s * nx for v in psi]
            else:
                ke = k + ke_off
                Bs = [B_[i] - nuSf * vol[i] / ke for i in range(nx)]     # A - F/k_e
                psi = thomas(A_, Bs, C_, Fphi)
                mu = sum(Fphi) / sum(nuSf * psi[i] * vol[i] for i in range(nx))   # = 1/k - 1/k_e
                kn = 1.0 / (mu + 1.0 / ke)
                s = sum(psi)
                phin = [v / s * nx for v in psi]
            hist.append(abs(kn - k))
            dk = abs(kn - k)
            k, phi = kn, phin
            if dk < tol and it > 2:
                break
        res[mode] = (k, it, hist)
    return res


# ------------------------------------------------------------------ GMRES on the sweep operator
def make_ops(L, c, N, nx):
    mu, w = sn_slab.gauss_legendre(N)
    dx = L / nx

    def sweep_iso(src):                       # phi = L^{-1} (src/2), vacuum faces
        q = [0.5 * s for s in src]
        phi, *_ = sn_slab.sweep(nx, dx, 1.0, q, mu, w, 'vacuum')
        return phi
    b = sweep_iso([1.0] * nx)
    K = lambda v: sweep_iso([c * x for x in v])
    return K, b


def si_solve(K, b, tol=1e-8, maxit=200000):
    x = [0.0] * len(b)
    for it in range(1, maxit + 1):
        xn = [bi + ki for bi, ki in zip(b, K(x))]
        err = max(abs(p - q) for p, q in zip(xn, x))
        x = xn
        if err < tol * max(abs(v) for v in x):
            return x, it
    return x, maxit


def gmres_solve(K, b, m=20, tol=1e-8, maxrestart=500):
    """Restarted GMRES(m) for (I - K) x = b with modified Gram-Schmidt and Givens rotations."""
    n = len(b)
    dot = lambda u, v: sum(p * q for p, q in zip(u, v))
    Aop = lambda v: [vi - ki for vi, ki in zip(v, K(v))]
    x = [0.0] * n
    bnorm = math.sqrt(dot(b, b))
    sweeps = 0
    for _ in range(maxrestart):
        r = [bi - ai for bi, ai in zip(b, Aop(x))]; sweeps += 1
        beta = math.sqrt(dot(r, r))
        if beta < tol * bnorm:
            return x, sweeps
        V = [[ri / beta for ri in r]]
        H = [[0.0] * m for _ in range(m + 1)]
        cs, sn, g = [0.0] * m, [0.0] * m, [beta] + [0.0] * m
        j_end = m
        for j in range(m):
            wv = Aop(V[j]); sweeps += 1
            for i in range(j + 1):
                H[i][j] = dot(wv, V[i])
                wv = [a - H[i][j] * vv for a, vv in zip(wv, V[i])]
            H[j + 1][j] = math.sqrt(dot(wv, wv))
            V.append([a / H[j + 1][j] for a in wv] if H[j + 1][j] > 0 else wv)
            for i in range(j):                                    # apply old rotations
                t = cs[i] * H[i][j] + sn[i] * H[i + 1][j]
                H[i + 1][j] = -sn[i] * H[i][j] + cs[i] * H[i + 1][j]
                H[i][j] = t
            den = math.hypot(H[j][j], H[j + 1][j])
            cs[j], sn[j] = H[j][j] / den, H[j + 1][j] / den
            H[j][j] = den; H[j + 1][j] = 0.0
            g[j + 1] = -sn[j] * g[j]; g[j] = cs[j] * g[j]
            if abs(g[j + 1]) < tol * bnorm:
                j_end = j + 1
                break
        y = [0.0] * j_end
        for i in range(j_end - 1, -1, -1):
            y[i] = (g[i] - sum(H[i][k] * y[k] for k in range(i + 1, j_end))) / H[i][i]
        for i in range(j_end):
            x = [xi + y[i] * vi for xi, vi in zip(x, V[i])]
    return x, sweeps


# ------------------------------------------------------------------ Markov-chain autocorrelation
def autocorr(alpha, delta, n, seed=24680):
    r = LCG48(seed)
    x, y, z = 0.5, 0.5, 0.5
    rr = math.sqrt(x * x + y * y + z * z)
    s, acc = [], 0
    for step in range(n + 10000):
        xn, yn, zn = x + delta * (r.next() - 0.5), y + delta * (r.next() - 0.5), z + delta * (r.next() - 0.5)
        rn = math.sqrt(xn * xn + yn * yn + zn * zn)
        if r.next() < math.exp(-2.0 * alpha * (rn - rr)):
            x, y, z, rr = xn, yn, zn, rn
            acc += step >= 10000
        if step >= 10000:
            s.append(-0.5 * alpha * alpha + (alpha - 1.0) / rr)
    m = sum(s) / n
    d = [v - m for v in s]
    c0 = sum(v * v for v in d) / n
    tau, t, rho = 0.5, 1, []
    while True:                                   # Sokal's automatic window: stop at t >= 6 tau
        ct = sum(d[i] * d[i + t] for i in range(n - t)) / (n - t)
        rho.append(ct / c0)
        tau += ct / c0
        if t >= 6 * tau or t > n // 10:
            break
        t += 1
    neff = n / (2 * tau)
    return m, math.sqrt(c0 / n), math.sqrt(c0 / neff), tau, acc / n, rho


if __name__ == '__main__':
    DEFAULT_ARGS = 'gmres 100 0.999 8 1000 20'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    mode = sys.argv[1]
    if mode == 'wielandt':
        a, off = float(sys.argv[2]), float(sys.argv[3])
        res = wielandt(a, off)
        for k_, v in res.items():
            print(f"{k_:9s}: k = {v[0]:.10f}   iterations = {v[1]}")
    elif mode == 'gmres':
        L, c, N, nx, m = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
        K, b = make_ops(L, c, N, nx)
        xs, its = si_solve(K, b)
        xg, sw = gmres_solve(K, b, m)
        print(f"L={L} c={c} S{N} cells={nx}: SI sweeps = {its}   phi(mid) = {xs[nx // 2]:.6f}   |   "
              f"GMRES({m}) sweeps = {sw}   phi(mid) = {xg[nx // 2]:.6f}")
    elif mode == 'autocorr':
        alpha, delta, n = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
        m, naive, err, tau, acc, _ = autocorr(alpha, delta, n)
        print(f"alpha={alpha} delta={delta} n={n}: E = {m:.6f}  naive err = {naive:.6f}  "
              f"tau_int = {tau:.2f}  N_eff = {n / (2 * tau):.0f}  err = {err:.6f}  acceptance = {acc:.3f}")
