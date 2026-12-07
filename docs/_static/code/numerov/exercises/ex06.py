#!/usr/bin/env python3
"""Exercise 6 of the Numerov course -- Smooth barrier (Poschl-Teller)  (hbar = m = 1).

Self-contained solution program; run:  python3 ex06.py
Output: printed tables and the figure ex6.png
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]


def style(ax):
    ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25, which="both")


def T_poschl(E, V0, w):
    k = np.sqrt(2 * E)
    s = 8 * V0 * w * w
    den = np.cosh(np.pi / 2 * np.sqrt(s - 1)) ** 2 if s > 1 else np.cos(np.pi / 2 * np.sqrt(1 - s)) ** 2
    return np.sinh(np.pi * k * w) ** 2 / (np.sinh(np.pi * k * w) ** 2 + den)


def scatter_smooth(E, h, Vf, X):
    k = np.sqrt(2 * E)
    N = int(round(2 * X / h)); x = -X + h * np.arange(N + 1)
    c = 1 + h * h * 2 * (E - Vf(x)) / 12
    psi = np.zeros(N + 1, complex)
    psi[N], psi[N - 1] = np.exp(1j * k * x[N]), np.exp(1j * k * x[N - 1])
    for n in range(N - 1, 0, -1):
        psi[n - 1] = ((12 - 10 * c[n]) * psi[n] - c[n + 1] * psi[n + 1]) / c[n - 1]
    M = np.array([[np.exp(1j * k * x[0]), np.exp(-1j * k * x[0])],
                  [np.exp(1j * k * x[1]), np.exp(-1j * k * x[1])]])
    A, B = np.linalg.solve(M, psi[:2])
    return 1 / abs(A) ** 2, abs(B) ** 2 / abs(A) ** 2


def ex6():
    print("\n### Exercise 6: smooth barrier V0/cosh^2(x/w), V0=5, w=0.5")
    V0, w, X = 5.0, 0.5, 12.0
    Vf = lambda x: V0 / np.cosh(x / w) ** 2
    print(f"  8 V0 w^2 = {8*V0*w*w}; V(+-{X}) = {Vf(X):.1e} (negligible)")
    for E in (1.0, 3.0, 5.0, 8.0):
        T, R = scatter_smooth(E, 0.01, Vf, X)
        print(f"  E={E}: T={T:.10f}  exact={T_poschl(E,V0,w):.10f}  |dT|={abs(T-T_poschl(E,V0,w)):.2e}  R+T-1={R+T-1:.1e}")
    hs = np.array([0.1, 0.05, 0.025, 0.0125, 0.00625, 0.003125])
    errs = {}
    for E in (2.0, 8.0):
        errs[E] = [abs(scatter_smooth(E, h, Vf, X)[0] - T_poschl(E, V0, w)) for h in hs]
        print(f"  E={E}: errors", " ".join(f"{e:.2e}" for e in errs[E]),
              " ratios", " ".join(f"{errs[E][i]/errs[E][i+1]:.1f}" for i in range(len(hs) - 1)),
              f" order={np.polyfit(np.log(hs[:5]), np.log(errs[E][:5]), 1)[0]:.2f}")
    # whole energy range at h = 0.01
    Eg = np.linspace(0.05, 15, 300)
    Tn = np.array([scatter_smooth(E, 0.01, Vf, X)[0] for E in Eg])
    Te = np.array([T_poschl(E, V0, w) for E in Eg])
    print(f"  max |dT| over 0<E<15 at h=0.01: {np.max(abs(Tn-Te)):.2e}")
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.7))
    ax[0].plot(Eg, Te, color="#888888", lw=1, label="exact (Pöschl–Teller)")
    ax[0].plot(Eg[::10], Tn[::10], "o", ms=4, color=C[0], label="Numerov h = 0.01")
    ax[0].set(xlabel="E", ylabel="T(E)", title=r"(a) $V=V_0/\cosh^2(x/w)$, $V_0=5$, $w=0.5$")
    ax[0].legend(frameon=False, fontsize=8)
    for i, E in enumerate((2.0, 8.0)):
        ax[1].loglog(hs, errs[E], "o-", color=C[i], lw=2, label=f"E = {E}")
    ax[1].loglog(hs, errs[8.0][0] * (hs / hs[0]) ** 4, ":", color="#888888", label=r"$\propto h^4$")
    ax[1].set(xlabel="h", ylabel=r"$|T-T_{exact}|$", title="(b) plain Numerov, no correction: order 4")
    ax[1].legend(frameon=False, fontsize=8)
    for a in ax: style(a)
    fig.tight_layout(); fig.savefig("ex6.png", dpi=170)


if __name__ == "__main__":
    ex6()
