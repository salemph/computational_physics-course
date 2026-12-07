#!/usr/bin/env python3
"""Exercise 2 of the Numerov course -- A better start (third-order Taylor start)  (hbar = m = 1).

Self-contained solution program; run:  python3 ex02.py
Output: printed tables and the figure ex2.png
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


def ex2():
    print("\n### Exercise 2: third-order Taylor start psi_1 = kh - (kh)^3/6")
    k, X = 2.0, 10.0
    Ns = [25, 50, 100, 200, 400, 800, 1600, 3200]
    res = {"exact": [], "Taylor 1st": [], "Taylor 3rd": []}
    hs = []
    for N in Ns:
        h = X / N; x = np.arange(N + 1) * h; hs.append(h)
        for lab, p1 in (("exact", np.sin(k * h)), ("Taylor 1st", k * h),
                        ("Taylor 3rd", k * h - (k * h) ** 3 / 6)):
            p = numerov(np.full(N + 1, k * k), 0.0, p1, h)
            res[lab].append(np.max(np.abs(p - np.sin(k * x))))
    print(f"{'N':>6} {'h':>8} {'exact':>10} {'Taylor1':>10} {'Taylor3':>10} {'ratio3':>7}")
    for i, N in enumerate(Ns):
        r = res["Taylor 3rd"][i - 1] / res["Taylor 3rd"][i] if i else np.nan
        print(f"{N:6d} {hs[i]:8.5f} {res['exact'][i]:10.3e} {res['Taylor 1st'][i]:10.3e} "
              f"{res['Taylor 3rd'][i]:10.3e} {r:7.2f}")
    hs = np.array(hs)
    for lab in res:
        print(f"  order {lab}: {np.polyfit(np.log(hs[:6]), np.log(res[lab][:6]), 1)[0]:.2f}")
    # decomposition: Taylor-3 error minus exact-start error = start-value contribution
    d = np.abs(np.array(res["Taylor 3rd"]) - np.array(res["exact"]))
    print("  start-value contribution |e3-e_exact|:", " ".join(f"{v:.1e}" for v in d))
    fig, ax = plt.subplots(figsize=(6, 3.8))
    for i, (lab, st) in enumerate(zip(res, ("o-", "s-", "^--"))):
        ax.loglog(hs, res[lab], st, color=C[i], lw=2, ms=7 - 2 * i, label=f"start: {lab}")
    ax.loglog(hs, res["exact"][0] * (hs / hs[0]) ** 4, ":", color="#888888", label=r"$\propto h^4$")
    ax.loglog(hs, res["Taylor 1st"][0] * (hs / hs[0]) ** 2, "--", color="#888888", label=r"$\propto h^2$")
    ax.set(xlabel="h", ylabel=r"max $|\psi-\sin kx|$", title="Ex. 2: effect of the starting value")
    ax.legend(frameon=False, fontsize=8); style(ax)
    fig.tight_layout(); fig.savefig("ex2.png", dpi=170)


if __name__ == "__main__":
    ex2()
