#!/usr/bin/env python3
"""Exercise 7 of the Numerov course -- One-sided shooting  (hbar = m = 1).

Self-contained solution program; run:  python3 ex07.py
Output: printed tables and the figure ex7.png
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]


def numerov(k2, p0, p1, h):
    c = 1.0 + h * h * k2 / 12.0
    p = np.zeros(len(k2)); p[0], p[1] = p0, p1
    for n in range(1, len(k2) - 1):
        p[n + 1] = ((12.0 - 10.0 * c[n]) * p[n] - c[n - 1] * p[n - 1]) / c[n + 1]
    return p


def style(ax):
    ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25, which="both")


def ex7():
    print("\n### Exercise 7: one-sided shooting for the oscillator ground state, h = 0.01")
    h = 0.01
    rows = []
    for L in (3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20, 30, 38):
        N = int(round(2 * L / h)); x = -L + h * np.arange(N + 1)
        def F(E):
            with np.errstate(all="ignore"):
                return numerov(2 * E - x * x, 0.0, 1e-10, h)[-1]
        a, b = 0.3, 0.7
        fa, fb = F(a), F(b)
        if not (np.isfinite(fa) and np.isfinite(fb)) or np.sign(fa) == np.sign(fb):
            rows.append((L, np.nan, "no sign change / overflow"))
            print(f"  L={L:3d}: psi_N(0.3)={fa:.2e}, psi_N(0.7)={fb:.2e} -> no usable bracket")
            continue
        for _ in range(100):
            m = 0.5 * (a + b); fm = F(m)
            if np.sign(fm) == np.sign(fa): a, fa = m, fm
            else: b = m
        E = 0.5 * (a + b)
        # sensitivity: how big is psi_N for dE = 1e-12 compared with its round-off noise?
        rows.append((L, E, ""))
        print(f"  L={L:3d}: E0 = {E:.15f}   |E0-0.5| = {abs(E-0.5):.2e}   e^(L^2/2)={np.exp(L*L/2):.1e}")
    # wavefunction obtained by one-sided shooting at the converged energy, L = 8
    L = 8.0; N = int(round(2 * L / h)); x = -L + h * np.arange(N + 1)
    E8 = [r[1] for r in rows if r[0] == 8][0]
    p = numerov(2 * E8 - x * x, 0.0, 1e-10, h)
    p /= np.max(abs(p[x < 0])) / np.pi ** -0.25          # scale so that psi(0) ~ exact
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    Ls = [r[0] for r in rows if np.isfinite(r[1])]
    es = [max(abs(r[1] - 0.5), 1e-17) for r in rows if np.isfinite(r[1])]
    ax[0].semilogy(Ls, es, "o-", color=C[0], lw=2)
    ax[0].axhline(3.9e-11, color="#888888", ls=":")
    ax[0].text(9, 1e-10, "h-discretisation level (h = 0.01)", fontsize=8, color="#555555")
    ax[0].set(xlabel="L (box [-L, L])", ylabel=r"$|E_0-0.5|$", title="(a) One-sided shooting: eigenvalue error")
    ax[1].semilogy(x, np.abs(p) + 1e-300, color=C[1], lw=2, label="one-sided Numerov at converged $E_0$")
    ax[1].semilogy(x, np.pi ** -0.25 * np.exp(-x * x / 2), ":", color="k", lw=1.5, label=r"exact $\pi^{-1/4}e^{-x^2/2}$")
    ax[1].set(ylim=(1e-16, 1e3), xlabel="x", ylabel=r"$|\psi(x)|$", title="(b) ...but the right tail is destroyed (L = 8)")
    ax[1].legend(frameon=False, fontsize=8, loc="lower center")
    i_bad = np.where((x > 0) & (np.abs(p) > 10 * np.pi ** -0.25 * np.exp(-x * x / 2)))[0]
    print(f"  L=8: one-sided psi departs from exact (factor 10) beyond x = {x[i_bad[0]]:.2f}; psi(L) = {p[-1]:.2e}")
    for a in ax: style(a)
    fig.tight_layout(); fig.savefig("ex7.png", dpi=170)


if __name__ == "__main__":
    ex7()
