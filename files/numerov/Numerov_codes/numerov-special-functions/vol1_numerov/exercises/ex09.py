#!/usr/bin/env python3
"""Exercise 9 of the Numerov course -- Finite square well  (hbar = m = 1).

Self-contained solution program; run:  python3 ex09.py
Output: printed tables and the figure ex9.png
"""
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]


def style(ax):
    ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25, which="both")


V0W, AW = 10.0, 2.0              # well depth and width


def well_exact():
    """Exact bound states from q tan(qa/2) = kappa (even), -q cot(qa/2) = kappa (odd)."""
    res = []
    f_even = lambda E: np.sqrt(2 * (V0W + E)) * np.tan(np.sqrt(2 * (V0W + E)) * AW / 2) - np.sqrt(-2 * E)
    f_odd = lambda E: -np.sqrt(2 * (V0W + E)) / np.tan(np.sqrt(2 * (V0W + E)) * AW / 2) - np.sqrt(-2 * E)
    Eg = np.linspace(-V0W + 1e-9, -1e-9, 200001)
    for f, par in ((f_even, "even"), (f_odd, "odd")):
        with np.errstate(all="ignore"):
            v = f(Eg)
        for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]:
            if np.isfinite(v[i]) and np.isfinite(v[i + 1]) and abs(v[i]) < 50 and abs(v[i + 1]) < 50:
                res.append((brentq(f, Eg[i], Eg[i + 1], xtol=1e-15), par))
    return sorted(res)


def well_solve(h, mode="corrected", L=8.0, Emin=None):
    """Two-sided shooting for the finite well; mode in {'misaligned','aligned','corrected'}."""
    shift = 0.37 * h if mode == "misaligned" else 0.0
    N = int(round(2 * L / h)); x = -L + shift + h * np.arange(N + 1)
    inside = np.abs(x) < AW / 2
    V = np.where(inside, -V0W, 0.0)
    edges = []
    if mode != "misaligned":
        for xe in (-AW / 2, AW / 2):
            i = int(np.argmin(abs(x - xe))); V[i] = -V0W / 2; edges.append(i)
    Vl = {edges[0]: 0.0, edges[1]: -V0W} if edges else {}
    Vr = {edges[0]: -V0W, edges[1]: 0.0} if edges else {}
    isedge = np.zeros(N + 1, bool); isedge[edges] = True
    m = int(np.argmin(abs(x)))                    # match at the centre of the well
    corr = mode == "corrected"

    def shoot(E):
        k2 = 2 * (E - V); c = 1 + h * h * k2 / 12
        def cc(j, centre):                        # weight of node j as seen from stencil 'centre'
            if corr and isedge[j] and not isedge[centre]:
                return 1 + h * h * 2 * (E - V[centre]) / 12
            return c[j]
        pL = np.zeros(N + 1); pL[1] = 1e-10
        for n in range(1, m + 1):
            rhs = (12 - 10 * c[n]) * pL[n] - cc(n - 1, n) * pL[n - 1]
            if corr and isedge[n]:
                dpsi = (3 * pL[n] - 4 * pL[n - 1] + pL[n - 2]) / (2 * h)   # from the left (known) side
                rhs += -h ** 3 / 12 * (2 * (E - Vr[n]) - 2 * (E - Vl[n])) * dpsi
            pL[n + 1] = rhs / cc(n + 1, n)
        pR = np.zeros(N + 1); pR[N - 1] = 1e-10
        for n in range(N - 1, m - 1, -1):
            rhs = (12 - 10 * c[n]) * pR[n] - cc(n + 1, n) * pR[n + 1]
            if corr and isedge[n]:
                dpsi = (-3 * pR[n] + 4 * pR[n + 1] - pR[n + 2]) / (2 * h)  # from the right side
                rhs += -h ** 3 / 12 * (2 * (E - Vr[n]) - 2 * (E - Vl[n])) * dpsi
            pR[n - 1] = rhs / cc(n - 1, n)
        pL /= np.max(abs(pL[:m + 2])); pR /= np.max(abs(pR[m - 1:]))
        D = pL[m + 1] * pR[m] - pL[m] * pR[m + 1]
        psi = np.concatenate([pL[:m + 1], pR[m + 1:] * pL[m + 1] / pR[m + 1]])  # glue (pR[m] may vanish for odd states)
        return D, psi

    Es = np.arange(-V0W + 0.01, -0.005, 0.01)
    Ds = np.array([shoot(E)[0] for E in Es])
    out = []
    for i in np.where(np.sign(Ds[:-1]) != np.sign(Ds[1:]))[0]:
        a, b, fa = Es[i], Es[i + 1], Ds[i]
        for _ in range(70):
            mm = 0.5 * (a + b); fm = shoot(mm)[0]
            if np.sign(fm) == np.sign(fa): a, fa = mm, fm
            else: b = mm
        E = 0.5 * (a + b)
        psi = shoot(E)[1]
        psi /= np.sqrt(np.sum(psi ** 2) * h)
        out.append((E, x, psi))
    return out


def ex9():
    print(f"\n### Exercise 9: finite square well V=-{V0W} for |x|<{AW/2}")
    ex = well_exact()
    for E, par in ex:
        q, kap = np.sqrt(2 * (V0W + E)), np.sqrt(-2 * E)
        lhs = q * np.tan(q * AW / 2) if par == "even" else -q / np.tan(q * AW / 2)
        print(f"  exact {par:4s}: E = {E:.12f}  q={q:.6f} kappa={kap:.6f}  check {lhs:.10f} = {kap:.10f}")
    st = well_solve(0.01)
    print("  Numerov, corrected scheme, h=0.01:")
    for (E, x, psi), (Ee, par) in zip(st, ex):
        q, kap = np.sqrt(2 * (V0W + E)), np.sqrt(-2 * E)
        lhs = q * np.tan(q * AW / 2) if par == "even" else -q / np.tan(q * AW / 2)
        print(f"   E = {E:.12f} ({par})  |dE| = {abs(E-Ee):.2e}   residual of exact condition {lhs-kap:.2e}"
              f"  parity check psi(x)={'+' if par=='even' else '-'}psi(-x): {np.max(abs(psi - (1 if par=='even' else -1)*psi[::-1])):.1e}")
    hs = np.array([0.1, 0.05, 0.025, 0.0125, 0.00625, 0.003125])
    errs = {m: [] for m in ("misaligned", "aligned", "corrected")}
    for h in hs:
        for mode in errs:
            r = well_solve(h, mode)
            errs[mode].append(max(abs(r[i][0] - ex[i][0]) for i in range(len(ex))))
    print(f"{'h':>9} {'misaligned':>12} {'aligned':>12} {'corrected':>12}   (max |dE| over all bound states)")
    for i, h in enumerate(hs):
        print(f"{h:9.5f} {errs['misaligned'][i]:12.2e} {errs['aligned'][i]:12.2e} {errs['corrected'][i]:12.2e}")
    for mm in errs:
        print(f"  order {mm}: {np.polyfit(np.log(hs[:5]), np.log(errs[mm][:5]), 1)[0]:.2f}")
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].plot([-3, -1, -1, 1, 1, 3], [0, 0, -V0W, -V0W, 0, 0], color="k", lw=1.5)
    for i, (E, x, psi) in enumerate(st):
        sel = abs(x) < 3
        ax[0].axhline(E, color="#dddddd", lw=.8)
        ax[0].plot(x[sel], E + 1.5 * psi[sel], color=C[i], lw=2, label=f"E = {E:.6f}")
    ax[0].set(xlabel="x", ylabel=r"$E + 1.5\,\psi(x)$", title="(a) Bound states of the finite well")
    ax[0].set(ylim=(-11, 2.5))
    ax[0].legend(frameon=False, fontsize=7, loc="upper center", ncol=3)
    st_ = {"misaligned": ("s--", C[1]), "aligned": ("^-.", C[3]), "corrected": ("o-", C[0])}
    for mm in errs:
        ax[1].loglog(hs, errs[mm], st_[mm][0], color=st_[mm][1], lw=2, label=mm)
    ax[1].loglog(hs, errs["corrected"][0] * (hs / hs[0]) ** 4, ":", color="#888888", label=r"$\propto h^4$")
    ax[1].set(xlabel="h", ylabel=r"max $|E_n-E_n^{exact}|$", title="(b) Convergence: the correction restores order 4")
    ax[1].legend(frameon=False, fontsize=8)
    for a in ax: style(a)
    fig.tight_layout(); fig.savefig("ex9.png", dpi=170)


if __name__ == "__main__":
    ex9()
