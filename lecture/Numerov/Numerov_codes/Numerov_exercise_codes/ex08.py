#!/usr/bin/env python3
"""Exercise 8 of the Numerov course -- Anharmonic oscillator  (hbar = m = 1).

Self-contained solution program; run:  python3 ex08.py
Output: printed tables and the figure ex8.png
"""
import sys
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# re-use the course code of Problem 3 (python/p3_harmonic_oscillator.py) unchanged
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import p3_harmonic_oscillator as P3  # noqa: E402

C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]


def style(ax):
    ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25, which="both")


def ho_basis_energies(lam, M=160):
    """Independent check: diagonalise H in the harmonic-oscillator basis."""
    n = np.arange(M + 4)
    X = np.diag(np.sqrt((n[1:]) / 2.0), 1); X = X + X.T
    X4 = np.linalg.matrix_power(X, 4)[:M, :M]
    H = np.diag(np.arange(M) + 0.5) + lam * X4
    return np.linalg.eigvalsh(H)


def ex8():
    print("\n### Exercise 8: anharmonic oscillator V = x^2/2 + lambda x^4")
    orig = P3.V
    lam_list = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1]
    table = {}
    for lam in lam_list:
        P3.V = lambda x, lam=lam: 0.5 * x * x + lam * x ** 4
        x, h, st = P3.eigenstates(nmax=3, L=6.0, N=1200, Emax=8.0)
        table[lam] = {n: E for n, E, _ in st}
    P3.V = orig
    print(f"{'lambda':>8} {'n':>2} {'E Numerov':>16} {'E basis':>16} {'dE/lambda':>11} {'1st-order coef':>14} {'1st-order E':>12}")
    for lam in lam_list:
        Eb = ho_basis_energies(lam)
        for n in (0, 1, 2):
            E = table[lam][n]
            c1 = 0.75 * (2 * n * n + 2 * n + 1)
            print(f"{lam:8.0e} {n:2d} {E:16.12f} {Eb[n]:16.12f} {(E-n-0.5)/lam:11.6f} {c1:14.4f} {n+0.5+c1*lam:12.6f}")
    lam = 0.1
    print(f"  lambda=0.1: E0 = {table[0.1][0]:.10f}; first order 0.575, 2nd order 0.575-21/8*0.01 = {0.575-21/8*0.01:.6f},"
          f" 3rd order + 333/16*0.001 = {0.575-0.02625+333/16*0.001:.6f}")
    fig, ax = plt.subplots(figsize=(6.2, 3.9))
    lams = np.array(lam_list)
    for i, n in enumerate((0, 1, 2)):
        y = [(table[l][n] - n - 0.5) / l for l in lam_list]
        ax.semilogx(lams, y, "o-", color=C[i], lw=2, label=f"n={n} Numerov")
        ax.axhline(0.75 * (2 * n * n + 2 * n + 1), color=C[i], ls=":", lw=1)
    ax.semilogx(lams, 0.75 - 21 / 8 * lams, "--", color="#888888", lw=1, label="n=0: 3/4 − (21/8)λ")
    ax.set(xlabel=r"$\lambda$", ylabel=r"$(E_n-E_n^{(0)})/\lambda$",
           title="Ex. 8: shift / λ → first-order coefficient (dotted) as λ→0")
    ax.legend(frameon=False, fontsize=8); style(ax)
    fig.tight_layout(); fig.savefig("ex8.png", dpi=170)


if __name__ == "__main__":
    ex8()
