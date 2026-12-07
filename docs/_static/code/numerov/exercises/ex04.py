#!/usr/bin/env python3
"""Exercise 4 of the Numerov course -- Dispersion relation in the scattering problem  (hbar = m = 1).

Self-contained solution program; run:  python3 ex04.py
Output: printed tables and the figure ex4.png
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]


def style(ax):
    ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25, which="both")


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


def ex4():
    print("\n### Exercise 4: plane waves e^{ikx} vs discrete e^{i k_h x}")
    V0, a = 5.0, 1.0
    Vf = lambda x: np.where((x > 0) & (x < a), V0, 0.0)
    hs = np.array([0.1, 0.05, 0.025, 0.0125, 0.00625, 0.003125])
    out = {}
    for E in (2.0, 8.0):
        Tex = T_square(E, V0, a) if E < V0 else 1 / (1 + V0 ** 2 * np.sin(np.sqrt(2 * (E - V0)) * a) ** 2 / (4 * E * (E - V0)))
        for pad in (2.0, 20.0):
            e1, e2 = [], []
            for h in hs:
                T1, _ = scatter(E, h, Vf, -pad, a + pad, False, edges=(0.0, a))
                T2, _ = scatter(E, h, Vf, -pad, a + pad, True, edges=(0.0, a))
                e1.append(abs(T1 - Tex)); e2.append(abs(T2 - Tex))
            out[E, pad] = (e1, e2)
            print(f" E={E}, padding={pad}:")
            for i, h in enumerate(hs):
                print(f"   h={h:8.5f}  |dT| e^ikx = {e1[i]:.3e}   e^ik_hx = {e2[i]:.3e}   ratio {e1[i]/e2[i]:.2f}")
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for j, E in enumerate((2.0, 8.0)):
        for i, pad in enumerate((2.0, 20.0)):
            e1, e2 = out[E, pad]
            ax[j].loglog(hs, e1, "o-", color=C[2 * i], lw=2, label=f"$e^{{ikx}}$, padding {pad:g}")
            ax[j].loglog(hs, e2, "s--", color=C[2 * i + 1], lw=2, label=f"$e^{{ik_hx}}$, padding {pad:g}")
        ax[j].set(xlabel="h", title=f"E = {E}"); style(ax[j])
    ax[0].set_ylabel(r"$|T-T_{exact}|$"); ax[0].legend(frameon=False, fontsize=7)
    fig.suptitle("Ex. 4: continuum vs discrete plane waves at the boundaries", fontsize=10)
    fig.tight_layout(); fig.savefig("ex4.png", dpi=170)


if __name__ == "__main__":
    ex4()
