#!/usr/bin/env python3
"""Exercise 5 of the Numerov course -- Thick barrier  (hbar = m = 1).

Self-contained solution program; run:  python3 ex05.py
Output: printed tables
"""
import numpy as np

def scatter(E, h, Vfun, xl, xr, use_kh=False, edges=(), V0jump=None):
    """Backward Numerov for a general potential.  edges: x-positions of jumps
    (assumed on nodes); for those the corrected scheme of Problem 2 is used."""
    k = np.sqrt(2 * E)
    N = int(round((xr - xl) / h)); x = xl + h * np.arange(N + 1)
    V = Vfun(x)
    eidx = [int(round((xe - xl) / h)) for xe in edges]
    Vl = {i: Vfun(np.array([x[i] - 1e-9]))[0] for i in eidx}
    Vr = {i: Vfun(np.array([x[i] + 1e-9]))[0] for i in eidx}
    for i in eidx:
        V[i] = 0.5 * (Vl[i] + Vr[i])
    c = 1 + h * h * 2 * (E - V) / 12
    isedge = np.zeros(N + 1, bool); isedge[eidx] = True
    if use_kh:   # discrete wave number of the Numerov plane wave
        a = (k * h) ** 2
        kk = np.arccos((1 - 5 * a / 12) / (1 + a / 12)) / h
    else:
        kk = k
    psi = np.zeros(N + 1, complex)
    psi[N], psi[N - 1] = np.exp(1j * kk * x[N]), np.exp(1j * kk * x[N - 1])
    for n in range(N - 1, 0, -1):
        cp, cm = c[n + 1], c[n - 1]
        if not isedge[n]:
            if n + 1 < N + 1 and isedge[n + 1]: cp = 1 + h * h * 2 * (E - V[n]) / 12
            if isedge[n - 1]: cm = 1 + h * h * 2 * (E - V[n]) / 12
        rhs = (12 - 10 * c[n]) * psi[n] - cp * psi[n + 1]
        if isedge[n]:
            jump = 2 * (E - Vr[n]) - 2 * (E - Vl[n])
            dpsi = (-3 * psi[n] + 4 * psi[n + 1] - psi[n + 2]) / (2 * h)
            rhs += -h ** 3 / 12 * jump * dpsi
        psi[n - 1] = rhs / cm
    M = np.array([[np.exp(1j * kk * x[0]), np.exp(-1j * kk * x[0])],
                  [np.exp(1j * kk * x[1]), np.exp(-1j * kk * x[1])]])
    A, B = np.linalg.solve(M, psi[:2])
    # flux: incident current is proportional to the (discrete) velocity, identical on both sides
    return 1 / abs(A) ** 2, abs(B) ** 2 / abs(A) ** 2


def T_square(E, V0, a):
    kap = np.sqrt(2 * (V0 - E))
    return 1 / (1 + V0 ** 2 * np.sinh(kap * a) ** 2 / (4 * E * (V0 - E)))


def ex5():
    print("\n### Exercise 5: thick barrier V0=5, a=6, E=1")
    V0, a, E = 5.0, 6.0, 1.0
    kap = np.sqrt(2 * (V0 - E))
    Tex = T_square(E, V0, a)
    Twkb = np.exp(-2 * kap * a)
    Tasym = 16 * E * (V0 - E) / V0 ** 2 * np.exp(-2 * kap * a)
    print(f"  kappa={kap:.5f}, kappa*a={kap*a:.4f}")
    print(f"  T exact          = {Tex:.6e}")
    print(f"  T WKB e^-2ka     = {Twkb:.6e}   ratio exact/WKB = {Tex/Twkb:.4f}")
    print(f"  T asymptotic 16E(V0-E)/V0^2 e^-2ka = {Tasym:.6e}  (prefactor {16*E*(V0-E)/V0**2:.3f})")
    Vf = lambda x: np.where((x > 0) & (x < a), V0, 0.0)
    rows = []
    for h in (0.05, 0.025, 0.0125, 0.00625, 0.003125):
        T, R = scatter(E, h, Vf, -2.0, a + 2.0, edges=(0.0, a))
        rows.append((h, T, abs(T - Tex) / Tex, R, R + T - 1))
        print(f"  h={h:8.5f}  T={T:.8e}  rel.err={abs(T-Tex)/Tex:.2e}   R={R:.17f}  R+T-1={R+T-1:.2e}")
    # growth factor inside the barrier
    print(f"  |A| ~ 1/sqrt(T) = {1/np.sqrt(Tex):.3e}  (amplitude grows by e^(kappa a)={np.exp(kap*a):.2e} across barrier)")
    # thickness scan
    print("  thickness scan, h=0.00625:")
    for aa in (1, 2, 4, 6, 8, 10, 12):
        Vf2 = lambda x, aa=aa: np.where((x > 0) & (x < aa), V0, 0.0)
        T, R = scatter(E, 0.00625, Vf2, -2.0, aa + 2.0, edges=(0.0, float(aa)))
        Te = T_square(E, V0, aa)
        print(f"    a={aa:3d}  T={T:.4e}  exact={Te:.4e}  rel.err={abs(T-Te)/Te:.2e}  WKB/exact={np.exp(-2*kap*aa)/Te:.3f}  R+T-1={R+T-1:.1e}")


if __name__ == "__main__":
    ex5()
