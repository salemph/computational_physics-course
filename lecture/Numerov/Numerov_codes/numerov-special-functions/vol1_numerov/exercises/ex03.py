#!/usr/bin/env python3
"""Exercise 3 of the Numerov course -- Points per wavelength  (hbar = m = 1).

Self-contained solution program; run:  python3 ex03.py
Output: printed tables and the figure ex3.png
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]


def numerov(k2, p0, p1, h):
    c = 1.0 + h * h * k2 / 12.0
    p = np.zeros(len(k2), dtype=np.result_type(p0, p1, float))
    p[0], p[1] = p0, p1
    for n in range(1, len(k2) - 1):
        p[n + 1] = ((12.0 - 10.0 * c[n]) * p[n] - c[n - 1] * p[n - 1]) / c[n + 1]
    return p


def style(ax):
    ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25, which="both")


def box_E(n, N, L=1.0):
    h = L / N
    f = lambda E: numerov(np.full(N + 1, 2 * E), 0.0, 1e-3 * h, h)[-1]
    Ex = (n * np.pi / L) ** 2 / 2
    a, b = Ex * (1 - 0.5 / n), Ex * (1 + 0.5 / n)          # brackets only the n-th zero
    fa = f(a)
    assert np.sign(fa) != np.sign(f(b))
    for _ in range(80):
        m = 0.5 * (a + b); fm = f(m)
        if np.sign(fm) == np.sign(fa): a, fa = m, fm
        else: b = m
    return 0.5 * (a + b), Ex


def ex3():
    print("\n### Exercise 3: smallest N giving E_10 with rel. error < 1e-6 (box L=1)")
    n = 10
    Ns, errs = [], []
    for N in range(20, 401, 2):
        E, Ex = box_E(n, N)
        Ns.append(N); errs.append(abs(E - Ex) / Ex)
    Ns, errs = np.array(Ns), np.array(errs)
    Nmin = Ns[np.argmax(errs < 1e-6)]
    lam = 2.0 / n
    print(f"  N_min = {Nmin}, rel.err = {errs[Ns == Nmin][0]:.3e}, previous N={Nmin-2}: {errs[Ns == Nmin-2][0]:.3e}")
    print(f"  wavelength lambda = 2L/n = {lam}, points per wavelength = {Nmin*lam:.1f}, k h = {n*np.pi/Nmin:.4f}")
    # theory: rel error of E ~ (k h)^4 / 240 for the box (from the dispersion relation)
    for N in (40, 100, Nmin, 200):
        E, Ex = box_E(n, N); kh = n * np.pi / N
        print(f"  N={N:4d} kh={kh:.3f} rel.err={abs(E-Ex)/Ex:.3e}  (kh)^4/240={kh**4/240:.3e}")
    # other n: N needed for 1e-6
    print("  points per wavelength needed for 1e-6, other states:")
    for nn in (1, 2, 5, 10, 20):
        for N in range(max(8, 20 * nn), 4000, 2):
            E, Ex = box_E(nn, N)
            if abs(E - Ex) / Ex < 1e-6:
                print(f"    n={nn:3d}: N_min={N:5d}  points/wavelength={N*2/nn:.1f}")
                break
    fig, ax = plt.subplots(figsize=(6, 3.8))
    ppw = Ns * lam
    ax.loglog(ppw, errs, color=C[0], lw=2, label=r"Numerov, $E_{10}$")
    ax.loglog(ppw, (2 * np.pi / ppw) ** 4 / 240, "--", color=C[1], label=r"$(kh)^4/240$")
    ax.axhline(1e-6, color="#888888", ls=":"); ax.axvline(Nmin * lam, color="#888888", ls=":")
    ax.text(Nmin * lam * 1.04, 3e-3, f"{Nmin*lam:.0f} points\nper wavelength", fontsize=8)
    ax.set(xlabel="grid points per wavelength", ylabel="relative error of $E_{10}$",
           title="Ex. 3: resolution needed for $10^{-6}$")
    ax.legend(frameon=False, fontsize=8); style(ax)
    fig.tight_layout(); fig.savefig("ex3.png", dpi=170)


if __name__ == "__main__":
    ex3()
