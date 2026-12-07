#!/usr/bin/env python3
"""sn_slab.py -- one-group discrete-ordinates (S_N) solver in slab geometry.

  mu dpsi/dx + Sig_t psi = (Sig_s phi + Q)/2 ,   phi = sum_n w_n psi_n ,  sum w_n = 2

Angle   : Gauss-Legendre S_N quadrature (nodes = roots of P_N, Newton iteration)
Space   : diamond difference (DD), optional set-to-zero negative-flux fix-up
Inner   : source iteration (SI), optional (inconsistent) diffusion synthetic
          acceleration (DSA) with a cell-centred diffusion correction
Outer   : power iteration for the k-eigenvalue
Beam    : first-collision source for a normally incident beam

References: Lewis & Miller (1984) Secs. 2-4, 3-2, 3-3, 3-5;
            Adams & Larsen (2002) Secs. 2-3.

usage:
  python3 sn_slab.py keff  2.256751 16 200 gl PUb    (half-thickness, N, cells, gl|dgl, material)
  python3 sn_slab.py beam  2.0 0.9 16 200              (T [mfp], c, N, cells)
  python3 sn_slab.py fixed 100 0.99 8 1000 dsa         (L [mfp], c, N, cells, si|dsa)
"""
import math
import sys

MATERIALS = {   # Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)
    'PUa': dict(nu=3.24, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
    'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),
    'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
    'Ub':  dict(nu=2.797101, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),
}


# ---------------------------------------------------------------- quadrature
def gauss_legendre(N):
    """Nodes/weights on [-1,1] by Newton iteration on P_N (recurrence 18.9.1 of DLMF)."""
    mu, w = [0.0] * N, [0.0] * N
    for i in range(N):
        x = math.cos(math.pi * (i + 0.75) / (N + 0.5))     # initial guess
        for _ in range(100):
            p0, p1 = 1.0, x
            for n in range(2, N + 1):
                p0, p1 = p1, ((2 * n - 1) * x * p1 - (n - 1) * p0) / n
            dp = N * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        mu[i] = x
        w[i] = 2.0 / ((1.0 - x * x) * dp * dp)
    order = sorted(range(N), key=lambda k: mu[k])
    return [mu[k] for k in order], [w[k] for k in order]


def double_gauss(N):
    """Double-Gauss (DP_{N/2-1}) set: Gauss-Legendre of order N/2 on each half-range
    [-1,0] and [0,1]; integrates half-range moments exactly (Lewis & Miller Sec. 3-2)."""
    m, w = gauss_legendre(N // 2)
    pos = [0.5 * (x + 1.0) for x in m]
    wp = [0.5 * v for v in w]
    return [-x for x in reversed(pos)] + pos, list(reversed(wp)) + wp


def quadrature(N, kind='gl'):
    return double_gauss(N) if kind == 'dgl' else gauss_legendre(N)


# ---------------------------------------------------------------- transport sweep
def sweep(nx, dx, sig_t, q_ang, mu, w, left_bc, fixup=False):
    """One DD sweep.  q_ang[i] = total isotropic angular source in cell i.
    Returns cell scalar flux, edge scalar flux, right-going current at x=L,
    left-going current at x=0 and number of negative fluxes encountered."""
    N = len(mu)
    phi = [0.0] * nx
    phie = [0.0] * (nx + 1)
    psi_left_out = [0.0] * N
    nneg = 0
    J_right = J_left = 0.0
    # mu < 0 : right -> left (vacuum at x = L)
    for n in range(N // 2):
        am = abs(mu[n])
        c2 = 2.0 * am / dx
        pin = 0.0
        phie[nx] += w[n] * pin
        for i in range(nx - 1, -1, -1):
            pc = (q_ang[i] + c2 * pin) / (sig_t + c2)
            pout = 2.0 * pc - pin
            if pout < 0.0:
                nneg += 1
                if fixup:
                    pout = 0.0
                    pc = (q_ang[i] + am * pin / dx) / sig_t
            phi[i] += w[n] * pc
            phie[i] += w[n] * pout
            pin = pout
        psi_left_out[n] = pin
        J_left += w[n] * am * pin
    # mu > 0 : left -> right
    for n in range(N // 2, N):
        am = mu[n]
        c2 = 2.0 * am / dx
        pin = psi_left_out[N - 1 - n] if left_bc == 'reflect' else 0.0
        phie[0] += w[n] * pin
        for i in range(nx):
            pc = (q_ang[i] + c2 * pin) / (sig_t + c2)
            pout = 2.0 * pc - pin
            if pout < 0.0:
                nneg += 1
                if fixup:
                    pout = 0.0
                    pc = (q_ang[i] + am * pin / dx) / sig_t
            phi[i] += w[n] * pc
            phie[i + 1] += w[n] * pout
            pin = pout
        J_right += w[n] * am * pin
    return phi, phie, J_right, J_left, nneg


# ---------------------------------------------------------------- diffusion (DSA)
def thomas(a, b, c, d):
    n = len(d)
    cp, dp = [0.0] * n, [0.0] * n
    cp[0], dp[0] = c[0] / b[0], d[0] / b[0]
    for i in range(1, n):
        m = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / m if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x = [0.0] * n
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def diffusion_correction(nx, dx, sig_t, sig_a, R, left_bc):
    """Solve -d/dx D df/dx + Sig_a f = R, cell-centred FD, Marshak vacuum BC."""
    D = 1.0 / (3.0 * sig_t)
    cc = D / dx ** 2
    a, b, c = [-cc] * nx, [2 * cc + sig_a] * nx, [-cc] * nx
    gb = (2.0 * D / dx) * 0.5 / (0.5 + 2.0 * D / dx) / dx   # vacuum-boundary leakage coeff
    b[-1] = cc + sig_a + gb
    b[0] = (cc + sig_a) if left_bc == 'reflect' else (cc + sig_a + gb)
    a[0] = 0.0
    c[-1] = 0.0
    return thomas(a, b, c, R)


# ---------------------------------------------------------------- solvers
def source_iteration(nx, dx, sig_t, sig_s, S, mu, w, left_bc='vacuum',
                     dsa=False, tol=1e-10, maxit=100000, fixup=False):
    """Inner iterations for a fixed isotropic source S (per cell).
    Returns phi, phie, J_right, J_left, iterations, spectral radius estimate."""
    phi = [0.0] * nx
    err_old, rho = None, 0.0
    for it in range(1, maxit + 1):
        q = [0.5 * (sig_s * phi[i] + S[i]) for i in range(nx)]
        phih, phie, Jr, Jl, _ = sweep(nx, dx, sig_t, q, mu, w, left_bc, fixup)
        if dsa:
            R = [sig_s * (phih[i] - phi[i]) for i in range(nx)]
            f = diffusion_correction(nx, dx, sig_t, sig_t - sig_s, R, left_bc)
            phin = [phih[i] + f[i] for i in range(nx)]
        else:
            phin = phih
        err = max(abs(phin[i] - phi[i]) for i in range(nx))
        if err_old is not None and err_old > 0:
            rho = err / err_old
        err_old = err
        phi = phin
        scale = max(abs(v) for v in phi) or 1.0
        if err < tol * scale:
            break
    return phi, phie, Jr, Jl, it, rho


def power_iteration(nx, dx, sig_t, sig_s, nusig_f, mu, w, left_bc='reflect',
                    tol=1e-10, dsa=False):
    phi = [1.0] * nx
    k = 1.0
    outer = inner = 0
    for outer in range(1, 2000):
        S = [nusig_f * phi[i] / k for i in range(nx)]
        phin, phie, _, _, it, _ = source_iteration(nx, dx, sig_t, sig_s, S, mu, w,
                                                    left_bc, dsa=dsa, tol=tol * 0.1)
        inner += it
        kn = k * sum(phin) / sum(phi)
        dk = abs(kn - k)
        k, phi = kn, phin
        if dk < tol and outer > 2:
            break
    return k, phi, phie, outer, inner


def cell_avg_exp(x0, x1):
    return (math.exp(-x0) - math.exp(-x1)) / (x1 - x0)


# ---------------------------------------------------------------- main
if __name__ == '__main__':
    DEFAULT_ARGS = 'keff 2.256751 16 200 gl PUb'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    mode = sys.argv[1]
    if mode == 'keff':
        a, N, nx = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
        kind = sys.argv[5] if len(sys.argv) > 5 else 'gl'
        mat = sys.argv[6] if len(sys.argv) > 6 else 'PUb'
        m_ = MATERIALS[mat]
        nu, sig_t, sig_s, sig_f = m_['nu'], m_['st'], m_['ss'], m_['sf']
        mu, w = quadrature(N, kind)
        dx = a / nx
        k, phi, phie, no, ni = power_iteration(nx, dx, sig_t, sig_s, nu * sig_f, mu, w)
        print(f"S{N}-{kind}  cells={nx}  k_eff = {k:.8f}   outer={no} inner={ni}")
        ratios = []
        for f in (0.25, 0.5, 0.75, 1.0):
            j = f * nx
            jl = int(j)
            val = phie[jl] if jl == j else phie[jl] + (j - jl) * (phie[jl + 1] - phie[jl])
            ratios.append(val / phie[0])
        print("phi(r)/phi(0) at r/rc = .25 .5 .75 1 :", " ".join(f"{v:.7f}" for v in ratios))
    elif mode == 'beam':
        T, c, N, nx = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
        mu, w = gauss_legendre(N)
        dx = T / nx
        S = [c * cell_avg_exp(i * dx, (i + 1) * dx) for i in range(nx)]   # first-collision source
        phi, phie, Jr, Jl, it, rho = source_iteration(nx, dx, 1.0, c, S, mu, w, 'vacuum')
        print(f"S{N} cells={nx}  transmission = {math.exp(-T) + Jr:.6f}  "
              f"reflection = {Jl:.6f}  (SI its={it})")
    elif mode == 'fixed':
        L, c, N, nx = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
        dsa = len(sys.argv) > 6 and sys.argv[6] == 'dsa'
        mu, w = gauss_legendre(N)
        dx = L / nx
        phi, phie, Jr, Jl, it, rho = source_iteration(nx, dx, 1.0, c, [1.0] * nx, mu, w,
                                                      'vacuum', dsa=dsa, tol=1e-8)
        print(f"S{N} cells={nx} c={c} {'DSA' if dsa else 'SI '}  iterations={it}  "
              f"spectral radius ~ {rho:.4f}   phi(mid) = {phi[nx // 2]:.6f}")
