# sn_k.py -- S_N k-eigenvalue of a slab, diamond difference.   Hook: SOURCE - SWEEP - SUM - UPDATE
import numpy as np
nu, sf, sc, ss = 2.70, 0.065280, 0.013056, 0.248064          # Ua one-group data
st, a, nx, N = sf + sc + ss, 2.872934, 200, 16                # half-slab: reflect at 0, vacuum at a
x, w = np.polynomial.legendre.leggauss(N//2)                  # double-Gauss: Gauss on each half
mu = np.r_[-(x[::-1] + 1)/2, (x + 1)/2]; w = np.r_[w[::-1], w]/2
dx, phi, k = a/nx, np.ones(nx), 1.0
for it in range(5000):
    q = 0.5*(ss + nu*sf/k)*phi                                 # SOURCE (isotropic, per unit mu)
    new, exit_left = np.zeros(nx), {}
    for m in range(N):                                         # SWEEP: mu<0 first (right -> left)
        c = 2*abs(mu[m])/dx
        pin = 0.0 if mu[m] < 0 else exit_left[N - 1 - m]       # vacuum at a; reflect at 0
        for i in (range(nx - 1, -1, -1) if mu[m] < 0 else range(nx)):
            pc = (q[i] + c*pin)/(st + c); pin = 2*pc - pin     # diamond difference
            new[i] += w[m]*pc                                  # SUM: phi = sum w psi
        if mu[m] < 0: exit_left[m] = pin
    knew = k*new.sum()/phi.sum()                               # UPDATE: ratio of fission sources
    phi, dk, k = new, abs(knew - k), knew
    if dk < 1e-10: break
print(f"S{N} double-Gauss, {nx} cells: k = {k:.7f}  ({it+1} iterations; exact 1)")
