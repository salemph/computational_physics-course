# Chapter 4 — Spherical Bessel functions and the spherical well

## 4.1 The function

The spherical Bessel functions solve (DLMF §10.47)

$$
x^{2}y'' + 2x\, y' + \left\lbrack x^{2} - l(l + 1) \right\rbrack\, y = 0,\quad\quad j_{l}(x) = \sqrt{\frac{\pi}{2x}}\, J_{l + 1/2}(x),\quad y_{l}(x) = \sqrt{\frac{\pi}{2x}}\, Y_{l + 1/2}(x).
$$python

Main properties (DLMF §10.49–§10.53, §10.60; Arfken et al. 2013, §14.7; Messiah 1961, App. B.6):

- Elementary closed forms: $`j_{0} = \frac{\sin x}{x}`$, $`j_{1} = \frac{\sin x}{x^{2}} - \frac{\cos x}{x}`$, $`y_{0} = - \frac{\cos x}{x}`$, $`y_{1} = - \frac{\cos x}{x^{2}} - \frac{\sin x}{x}`$; in general (Rayleigh) $`j_{l} = ( - x)^{l}(\frac{1}{x}\frac{d}{dx})^{l}\frac{\sin x}{x}`$.
- Recurrence (for both $`j_{l}`$ and $`y_{l}`$): $`f_{l + 1} = \frac{2l + 1}{x}f_{l} - f_{l - 1}`$; derivative $`j_{l}' = j_{l - 1} - \frac{l + 1}{x}j_{l}`$.
- Small-$`x`$ series: $`j_{l}(x) = \frac{x^{l}}{(2l + 1)!!}\left\lbrack 1 - \frac{x^{2}}{2(2l + 3)} + \ldots \right\rbrack`$.
- Cross product: $`j_{l}(x)\, y_{l - 1}(x) - j_{l - 1}(x)\, y_{l}(x) = x^{- 2}`$ (DLMF §10.50).
- Plane-wave expansion: $`e^{ikz} = \sum_{l}^{}i^{l}(2l + 1)j_{l}(kr)P_{l}\left( \cos\theta \right)`$ (DLMF §10.60) — the basis of partial-wave scattering theory.
- Zeros $`z_{l,s}`$ of $`j_{l}`$: $`z_{0,s} = s\pi`$; they interlace and determine the spectrum of the spherical well.

<figure>
<img src="docs/special-functions/media/media/image21.png" style="width:5.83333in;height:2.21667in" alt="j_l with its first zeros, and the singular y_l." />
<figcaption><p><math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>j</mi><mi>l</mi></msub><annotation encoding="application/x-tex">j_{l}</annotation></semantics></math> with its first zeros, and the singular <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>y</mi><mi>l</mi></msub><annotation encoding="application/x-tex">y_{l}</annotation></semantics></math>.</p></figcaption>
</figure>

## 4.2 The physics: spherical infinite well

For $`V = 0`$ inside a sphere of radius 1 and an infinite wall at $`r = 1`$, $`\psi = R(r)Y_{lm}`$, $`u = rR`$:

$$
u'' + \left\lbrack 2E - \frac{l(l + 1)}{r^{2}} \right\rbrack u = 0,\quad\quad u(0) = u(1) = 0,\quad\quad E_{l,s} = \frac{z_{l,s}^{2}}{2},\quad R = \frac{\sqrt{2}\, j_{l}\left( z_{l,s}r \right)}{\left| j_{l + 1}\left( z_{l,s} \right) \right|}.
$$

Each level is $`(2l + 1)`$-fold degenerate. This is the simplest model of a nucleus or a quantum dot: the level order $`1s,1p,1d,2s,1f,2p,1g,\ldots`$ and the cumulative occupancies $`2,8,18,20,34,40,58,68,90,92,\ldots`$ reproduce the first nuclear magic numbers 2, 8, 20 and, after the spin–orbit splitting is added, 28, 50, 82, 126 (Bohr & Mottelson 1969, vol. I, §2-4).

## 4.3 Analytical scheme

**Part A.**

1.  Upward recurrence from the closed forms — **stable for** $`y_{l}`$, **unstable for** $`j_{l}`$ **when** $`l > x`$ ($`j_{l}`$ is minimal).
2.  **Miller’s algorithm for** $`j_{l}`$: start at $`M = l + x + 20 + \sqrt{40(l + x)}`$, recur downwards, normalise with $`j_{0} = sinx/x`$ (or with $`j_{1}`$ where $`j_{0}`$ is near a zero).
3.  For $`x < 10^{- 3}`$: the series — the closed forms suffer catastrophic cancellation (e.g. $`j_{3}`$ is a difference of terms of size $`x^{- 4}`$ whose result is $`x^{3}/105`$).
4.  Zeros: scan with step 0.1, then Newton.

**Part B.** Numerov for $`u = rR`$ with Frobenius series $`u = r^{l + 1}\sum a_{k}r^{2k}`$, $`2k(2k + 2l + 1)a_{k} = - 2Ea_{k - 1}`$, evaluated at the first nodes (here $`u`$ is analytic, so this is sufficient), compared with the naive start $`u_{1} = h^{l + 1}`$; outward shooting and bisection as in Chapter 3.

## 4.4 Logic chart

See the logic chart of Section 3.4: the program is identical except for $`k^{2}`$, the Frobenius recurrence and the exact solution.

## 4.5 Python 3 code

File: `ch4_spherical_bessel_well.py`

    #!/usr/bin/env python3
    """
    Chapter 4 -- SPHERICAL BESSEL FUNCTIONS and the SPHERICAL INFINITE WELL
    =======================================================================
    Part A : computation of j_l(x), y_l(x)
             * closed forms j_0 = sin x / x, j_1, y_0, y_1           DLMF §10.49
             * upward recurrence f_{l+1} = (2l+1)/x f_l - f_{l-1}   DLMF §10.51
               (stable for y_l, UNSTABLE for j_l when l > x)
             * Miller downward recurrence for j_l, normalised by j_0 = sin x / x
             * small-x series  j_l ~ x^l/(2l+1)!! (1 - x^2/(2(2l+3)) + ...)  DLMF §10.53
             * zeros z_{l,s}: bisection bracket + Newton, j_l' = j_{l-1} - (l+1) j_l / x
             * verification: cross product j_l y_{l-1} - j_{l-1} y_l = x^{-2} (DLMF §10.50),
               mpmath reference, scipy spherical_jn
    Part B : particle in a spherical infinite well of radius 1 (hbar = m = 1)
             psi = R(r) Y_lm,  u = r R :
             u'' + [ 2E - l(l+1)/r^2 ] u = 0 ,  u(1) = 0 ,  u ~ r^{l+1}  (analytic!)
             exact  E_{l,s} = z_{l,s}^2/2,  R = sqrt(2) j_l(z r)/|j_{l+1}(z)|
             Numerov outward shooting, bisection on u(1)
             * verification: normalisation, comparison with j_l, orthogonality, <r^2>
             * error analysis: here the first-node start is harmless (u is analytic),
               in contrast with Chapters 2-3; h^4 law, Richardson
    Outputs: tables + ch4_functions.png, ch4_partA_errors.png, ch4_well.png, ch4_convergence.png
    """
    import numpy as np
    import mpmath as mp
    from scipy.special import spherical_jn
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#7a5cd6"]
    mp.mp.dps = 50


    def style(ax):
        ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25, which="both")


    def ref_j(l, x):
        return float(mp.sqrt(mp.pi / (2 * mp.mpf(x))) * mp.besselj(l + mp.mpf(1) / 2, x))


    def ref_y(l, x):
        return float(mp.sqrt(mp.pi / (2 * mp.mpf(x))) * mp.bessely(l + mp.mpf(1) / 2, x))


    # ============================================================ PART A
    def j_up(L, x):
        j = np.zeros(L + 1); j[0] = np.sin(x) / x
        if L >= 1: j[1] = np.sin(x) / x ** 2 - np.cos(x) / x
        for l in range(1, L):
            j[l + 1] = (2 * l + 1) / x * j[l] - j[l - 1]
        return j


    def y_up(L, x):
        y = np.zeros(L + 1); y[0] = -np.cos(x) / x
        if L >= 1: y[1] = -np.cos(x) / x ** 2 - np.sin(x) / x
        for l in range(1, L):
            y[l + 1] = (2 * l + 1) / x * y[l] - y[l - 1]
        return y


    def j_series(l, x, nterm=30):
        df = np.prod(np.arange(1, 2 * l + 2, 2, dtype=float))
        s, t = 0.0, 1.0
        for k in range(nterm):
            s += t
            t *= -x * x / (2 * (k + 1) * (2 * l + 2 * k + 3))
        return x ** l / df * s


    def j_miller(L, x, M=None):
        """downward recurrence from M, normalised with j_0 = sin x / x"""
        if x < 1e-3:                                    # tiny x: series is exact to round-off
            return np.array([j_series(l, x) for l in range(L + 1)])
        if M is None:
            M = L + int(x) + 20 + int(np.sqrt(40 * (L + x)))
        f = np.zeros(M + 2); f[M] = 1e-30
        for l in range(M, 0, -1):
            f[l - 1] = (2 * l + 1) / x * f[l] - f[l + 1]
            if abs(f[l - 1]) > 1e250: f[l - 1:] *= 1e-250
        j0 = np.sin(x) / x
        # normalise with the larger of j_0, j_1 (j_0 vanishes at x = k pi)
        j1 = np.sin(x) / x ** 2 - np.cos(x) / x
        scale = j0 / f[0] if abs(j0) > abs(j1) else j1 / f[1]
        return f[:L + 1] * scale


    def jl(l, x):
        return j_miller(l + 1, x)[l]


    def jl_zeros(l, S):
        """first S zeros: bracket by scanning (step 0.1), then Newton"""
        zs = []
        x = l + 0.5 if l > 0 else 1.0
        prev = jl(l, x)
        while len(zs) < S:
            x2 = x + 0.1; cur = jl(l, x2)
            if np.sign(cur) != np.sign(prev):
                z = 0.5 * (x + x2)
                for _ in range(50):
                    jj = j_miller(l + 1, z)
                    d = (jj[l - 1] - (l + 1) / z * jj[l]) if l > 0 else -jj[1]
                    dz = jj[l] / d; z -= dz
                    if abs(dz) < 1e-15 * z: break
                zs.append(z)
            x, prev = x2, cur
        return np.array(zs)


    def partA():
        print("=" * 78)
        print("PART A  Spherical Bessel functions j_l, y_l")
        print("=" * 78)
        print(f"{'l':>3} {'x':>6} {'j_l Miller':>24} {'mpmath':>24} {'rel.err Miller':>15} {'rel.err upward':>15}")
        for l, x in ((2, 5.0), (5, 1.0), (10, 2.0), (20, 30.0), (30, 1.0), (3, 1e-4)):
            ref = ref_j(l, x); jm = jl(l, x); ju = j_up(l, x)[l]
            print(f"{l:3d} {x:6.0e} {jm:24.15e} {ref:24.15e} {abs(jm-ref)/abs(ref):15.2e} {abs(ju-ref)/abs(ref):15.2e}")
        print("\ny_l by upward recurrence (stable):")
        for l, x in ((5, 1.0), (20, 3.0), (30, 1.0)):
            ref = ref_y(l, x); yu = y_up(l, x)[l]
            print(f"  l={l:2d} x={x}: y_l = {yu:.15e}  mpmath {ref:.15e}  rel.err {abs(yu-ref)/abs(ref):.1e}")
        print("\nCross product  j_l y_{l-1} - j_{l-1} y_l - 1/x^2  (independent check, DLMF §10.50):")
        for x in (0.5, 3.0, 20.0):
            jj = j_miller(25, x); yy = y_up(25, x)
            cp = max(abs((jj[l] * yy[l - 1] - jj[l - 1] * yy[l]) * x * x - 1) for l in range(1, 26))
            print(f"  x={x:5.1f}: max over l=1..25 of |x^2 (j_l y_(l-1) - j_(l-1) y_l) - 1| = {cp:.1e}")
        xs = np.linspace(0.05, 40, 80)
        print(f"  max |j_miller - scipy spherical_jn| (l<=15, 0.05<x<40) = "
              f"{max(np.max(abs(j_miller(15, x) - spherical_jn(np.arange(16), x))) for x in xs):.1e}")
        z = {l: jl_zeros(l, 4) for l in range(4)}
        for l in range(4):
            refz = [float(mp.findroot(lambda t: mp.sqrt(mp.pi/(2*t))*mp.besselj(l+0.5, t), v)) for v in z[l]]
            print(f"  zeros j_{l}: " + ", ".join(f"{v:.12f}" for v in z[l]) + f"   max err vs mpmath {max(abs(z[l]-refz)):.1e}")

        # error data
        ls = np.arange(0, 31)
        ref1 = np.array([ref_j(l, 1.0) for l in ls])
        e_up = abs(j_up(30, 1.0) - ref1) / abs(ref1)
        e_dn = abs(j_miller(30, 1.0) - ref1) / abs(ref1)
        xx = np.logspace(-6, 0, 120)
        ref3 = np.array([ref_j(3, x) for x in xx])
        j3_closed = (15 / xx ** 4 - 6 / xx ** 2) * np.sin(xx) - (15 / xx ** 3 - 1 / xx) * np.cos(xx)  # DLMF §10.49
        e_cl = abs(j3_closed / xx * 1 - ref3) / abs(ref3)
        e_cl = abs(((15 / xx ** 3 - 6 / xx) * np.sin(xx) - (15 / xx ** 2 - 1) * np.cos(xx)) / xx - ref3) / abs(ref3)
        e_mi = np.array([abs(jl(3, x) - r) / abs(r) for x, r in zip(xx, ref3)])
        print("\nj_3 closed trigonometric form vs Miller at small x (relative error):")
        for x in (1e-1, 1e-2, 1e-3, 1e-4):
            i = np.argmin(abs(xx - x))
            print(f"  x={xx[i]:.0e}: closed form {e_cl[i]:.1e}   Miller/series {e_mi[i]:.1e}")

        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        xg = np.linspace(0.01, 15, 500)
        for l in range(4):
            ax[0].plot(xg, [jl(l, v) for v in xg], color=C[l], lw=2, label=f"$j_{l}$")
            ax[0].plot(z[l][:3], 0 * z[l][:3], "o", ms=4, color=C[l])
        ax[0].axhline(0, color="#888888", lw=.8)
        ax[0].set(xlabel="x", title=r"(a) $j_l(x)$ and zeros $z_{l,s}$")
        ax[0].legend(frameon=False, fontsize=8, ncol=4)
        for l in range(3):
            ax[1].plot(xg[20:], [y_up(l, v)[l] for v in xg[20:]], color=C[l], lw=2, label=f"$y_{l}$")
        ax[1].set(ylim=(-1.5, 0.5), xlabel="x", title=r"(b) $y_l(x)$ (singular at the origin)")
        ax[1].legend(frameon=False, fontsize=8)
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch4_functions.png", dpi=170)

        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        ax[0].semilogy(ls, e_up + 1e-18, "s-", color=C[1], lw=1.5, ms=4, label="upward recurrence")
        ax[0].semilogy(ls, e_dn + 1e-18, "o-", color=C[0], lw=1.5, ms=4, label="downward (Miller)")
        ax[0].set(xlabel="l", ylabel="relative error", title=r"(a) $j_l(1)$: direction of recurrence")
        ax[0].legend(frameon=False, fontsize=8)
        ax[1].loglog(xx, e_cl + 1e-18, color=C[1], lw=1.5, label="closed trigonometric form")
        ax[1].loglog(xx, e_mi + 1e-18, color=C[0], lw=1.5, label="Miller / series")
        ax[1].set(xlabel="x", ylabel="relative error", title=r"(b) $j_3(x)$ for small x: cancellation")
        ax[1].legend(frameon=False, fontsize=8)
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch4_partA_errors.png", dpi=170)
        return z


    # ============================================================ PART B
    def frobenius(r, l, E, nterm=40):
        """u = r^{l+1} sum a_k r^{2k},  2k(2k+2l+1) a_k = -2E a_{k-1}"""
        r = np.asarray(r, float); s = np.zeros_like(r); a = 1.0; p = np.ones_like(r)
        for k in range(nterm):
            s += a * p
            a = -2 * E * a / ((2 * k + 2) * (2 * k + 2 * l + 3)); p = p * r * r
        return r ** (l + 1) * s


    def simpson(y, h):
        return h / 3 * (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum())


    def shoot(E, l, N, rs, naive=False):
        h = 1.0 / N; r = h * np.arange(N + 1)
        k2 = np.zeros(N + 1); k2[1:] = 2 * E - l * (l + 1) / r[1:] ** 2
        c = 1 + h * h * k2 / 12
        if naive:                                   # u0 = 0, u1 = h^{l+1}, c0 u0 = 0
            js = 0; u = np.zeros(N + 1); u[1] = h ** (l + 1)
        else:
            js = max(1, int(rs / h + 0.5))
            u = np.zeros(N + 1); u[:js + 2] = frobenius(r[:js + 2], l, E)
        for n in range(js + 1, N):
            u[n + 1] = ((12 - 10 * c[n]) * u[n] - c[n - 1] * u[n - 1]) / c[n + 1]
        return u, r


    def eigen(l, s, N, z, rs=0.0, naive=False):
        Ex = z[l][s - 1] ** 2 / 2
        a, b = Ex * 0.85, Ex * 1.15
        fa = shoot(a, l, N, rs, naive)[0][-1]
        for _ in range(64):
            mid = 0.5 * (a + b); fm = shoot(mid, l, N, rs, naive)[0][-1]
            if np.sign(fm) == np.sign(fa): a, fa = mid, fm
            else: b = mid
        E = 0.5 * (a + b)
        u, r = shoot(E, l, N, rs, naive)
        u /= np.sqrt(simpson(u * u, r[1]))
        zz = z[l][s - 1]
        ex = r * np.array([jl(l, zz * v) if v > 0 else (1.0 if l == 0 else 0.0) * zz for v in r]) * np.sqrt(2) / abs(jl(l + 1, zz))
        ex[0] = 0.0
        if np.dot(u, ex) < 0: u = -u
        return E, u, r, ex


    def r2_exact(l, z):
        """<r^2> = int_0^1 j_l(zr)^2 r^4 dr / int_0^1 j_l(zr)^2 r^2 dr, by 50-digit quadrature"""
        f = lambda t: mp.besselj(l + mp.mpf(1) / 2, z * t) ** 2 / t       # = (2 z/pi) j_l^2 * t^... common factor
        num = mp.quad(lambda t: f(t) * t ** 4, [0, 1]); den = mp.quad(lambda t: f(t) * t ** 2, [0, 1])
        return float(num / den)


    def order(hs, e):
        """observed order, fitted only on the range where the error still drops (>6x per halving)"""
        idx = [0]
        for i in range(len(e) - 1):
            if e[i] / e[i + 1] > 6: idx.append(i + 1)
            else: break
        idx = idx[1:] if len(idx) > 3 else idx
        return np.polyfit(np.log(np.array(hs)[idx]), np.log(np.array(e)[idx]), 1)[0]


    def partB(z):
        print("\n" + "=" * 78)
        print("PART B  Spherical infinite well, radius 1: Numerov in u = r R, N = 400, Frobenius start at first nodes")
        print("=" * 78)
        Eg = np.linspace(0.5, 80, 800)
        F = np.array([shoot(E, 1, 400, 0.0)[0][-1] for E in Eg])
        roots = [0.5 * (Eg[i] + Eg[i + 1]) for i in np.where(np.sign(F[:-1]) != np.sign(F[1:]))[0]]
        print("  scan l=1: sign changes of u(1;E) near " + ", ".join(f"{v:.2f}" for v in roots)
              + "  (exact " + ", ".join(f"{v**2/2:.2f}" for v in z[1][:4]) + ")")
        print(f"\n{'l':>2} {'s':>2} {'E Numerov':>17} {'z^2/2 (Part A)':>17} {'|dE|':>9} {'norm':>15} {'max|u-u_ex|':>12} {'<r^2>':>9} {'exact':>9}")
        store = {}
        for (l, s) in ((0, 1), (0, 2), (1, 1), (1, 2), (2, 1), (3, 1)):
            E, u, r, ex = eigen(l, s, 400, z)
            Ex = z[l][s - 1] ** 2 / 2
            zz = z[l][s - 1]
            store[l, s] = (u, r, ex)
            print(f"{l:2d} {s:2d} {E:17.12f} {Ex:17.12f} {abs(E-Ex):9.1e} {simpson(u*u,r[1]):15.12f} {np.max(abs(u-ex)):12.1e} "
                  f"{simpson(u*u*r*r,r[1]):9.6f} {r2_exact(l, zz):9.6f}")
        ov = max(abs(simpson(store[0, 1][0] * store[0, 2][0], 1 / 400)), abs(simpson(store[1, 1][0] * store[1, 2][0], 1 / 400)))
        print(f"  orthogonality (same l, different s): max |<u|u'>| = {ov:.1e}")

        Ns = np.array([20, 40, 80, 160, 320, 640, 1280])
        hs = 1.0 / Ns
        err = {}
        for l in (0, 1, 2):
            Ex = z[l][0] ** 2 / 2
            err[l, "naive"] = [abs(eigen(l, 1, N, z, naive=True)[0] - Ex) for N in Ns]
            err[l, "Frobenius"] = [abs(eigen(l, 1, N, z)[0] - Ex) for N in Ns]
        print("\nError of E_{l,1} vs h: naive start (u0=0, u1=h^(l+1))  vs  Frobenius values at the first nodes")
        print(f"{'N':>6} {'h':>9}" + "".join(f" {'l=%d naive' % l:>12} {'l=%d Frob.' % l:>11}" for l in (0, 1, 2)))
        for i, N in enumerate(Ns):
            print(f"{N:6d} {hs[i]:9.6f}" + "".join(f" {err[l,'naive'][i]:12.2e} {err[l,'Frobenius'][i]:11.2e}" for l in (0, 1, 2)))
        for l in (0, 1, 2):
            for lab in ("naive", "Frobenius"):
                print(f"  l={l} {lab:10s}: observed order {order(hs, err[l, lab]):.2f}")
        E1 = eigen(1, 1, 80, z)[0]; E2 = eigen(1, 1, 160, z)[0]; ER = (16 * E2 - E1) / 15
        print(f"Richardson l=1: E(1/80)={E1:.12f} E(1/160)={E2:.12f} E_R={ER:.12f} err={abs(ER-z[1][0]**2/2):.1e}")

        fig, ax = plt.subplots(1, 2, figsize=(10, 3.9))
        for i, (l, s) in enumerate(((0, 1), (0, 2), (1, 1), (2, 1), (3, 1))):
            u, r, ex = store[l, s]
            ax[0].plot(r, u, color=C[i], lw=2, label=f"l={l}, s={s}")
            ax[0].plot(r[::16], ex[::16], "o", ms=2.5, color="#333333")
        ax[0].set(xlabel="r", ylabel="u(r) = r R(r)", title=r"(a) Numerov vs $\sqrt{2}\,r\,j_l(zr)/|j_{l+1}(z)|$ (dots)")
        ax[0].legend(frameon=False, fontsize=7, ncol=2)
        lev = sorted([(z[l][s] ** 2 / 2, l, s + 1) for l in range(4) for s in range(3) if z[l][s] ** 2 / 2 < 60])
        for E, l, s in lev:
            ax[1].hlines(E, l - 0.3, l + 0.3, color=C[l], lw=2.5)
            ax[1].text(l + 0.33, E, f"{s}{'spdf'[l]}", fontsize=7, va="center")
        ax[1].set(xticks=range(4), xticklabels=["s (l=0)", "p (l=1)", "d (l=2)", "f (l=3)"], ylabel="E",
                  title="(b) Level scheme $E=z_{l,s}^2/2$ (cf. nuclear shell model)")
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch4_well.png", dpi=170)

        fig, ax = plt.subplots(figsize=(6.6, 5.4))
        for i, l in enumerate((0, 1, 2)):
            ax.loglog(hs, err[l, "naive"], "s--", color=C[i], lw=1.5, ms=5, label=f"l={l}: naive start $u_1=h^{{l+1}}$")
            ax.loglog(hs, err[l, "Frobenius"], "o-", color=C[i], lw=2, ms=5, label=f"l={l}: Frobenius values at first nodes")
        ax.loglog(hs, err[0, "Frobenius"][0] * (hs / hs[0]) ** 4, ":", color="#888888", label=r"$\propto h^4$")
        ax.loglog(hs, err[1, "naive"][0] * (hs / hs[0]) ** 3, "-.", color="#888888", label=r"$\propto h^3$")
        ax.set(xlabel="h = 1/N", ylabel=r"$|E_{l,1}-z_{l,1}^2/2|$", title="Spherical well: analytic u = r R needs no special start\n(only the naive $u_1$ for l = 1 is wrong)")
        ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2); style(ax)
        fig.tight_layout(); fig.savefig("ch4_convergence.png", dpi=170)


    if __name__ == "__main__":
        z = partA(); partB(z)

## 4.6 Fortran 2008 code

File: `ch4_spherical_bessel_well.f90`

    !=======================================================================
    ! Chapter 4 -- SPHERICAL BESSEL FUNCTIONS and the SPHERICAL WELL (F2008)
    ! Part A: j_l by Miller downward recurrence (normalised by j_0 or j_1),
    !         y_l by the stable upward recurrence, small-x series, zeros;
    !         checks: cross product x^2 (j_l y_{l-1} - j_{l-1} y_l) = 1 and
    !         j_l(x) = sqrt(pi/2x) J_{l+1/2}(x) for l = 0 (sin x / x)
    ! Part B: u = r R,  u'' + [2E - l(l+1)/r^2] u = 0,  u(1) = 0
    !         Numerov + bisection; naive start vs Frobenius values
    ! Output: screen tables + ch4_f_conv.dat
    ! Compile: gfortran -O2 -o ch4 ch4_spherical_bessel_well.f90 && ./ch4
    !=======================================================================
    module sph_mod
      implicit none
      integer,  parameter :: dp = kind(1.0d0)
      real(dp), parameter :: pi = 3.141592653589793238_dp
    contains
      real(dp) function j_series(l, x)
        integer,  intent(in) :: l
        real(dp), intent(in) :: x
        real(dp) :: df, t
        integer  :: k
        df = 1.0_dp
        do k = 1, 2*l+1, 2
           df = df*k
        end do
        j_series = 0.0_dp; t = 1.0_dp
        do k = 0, 29
           j_series = j_series + t
           t = -t*x*x/(2*(k + 1)*(2*l + 2*k + 3))
        end do
        j_series = x**l/df*j_series
      end function j_series

      subroutine j_miller(L, x, jv)
        integer,  intent(in)  :: L
        real(dp), intent(in)  :: x
        real(dp), intent(out) :: jv(0:L)
        real(dp), allocatable :: f(:)
        real(dp) :: j0, j1, scale
        integer  :: M, k
        if (x < 1.0d-3) then
           do k = 0, L
              jv(k) = j_series(k, x)
           end do
           return
        end if
        M = L + int(x) + 20 + int(sqrt(40*(L + x)))
        allocate(f(0:M+1)); f = 0.0_dp; f(M) = 1.0d-30
        do k = M, 1, -1
           f(k-1) = (2*k + 1)/x*f(k) - f(k+1)
           if (abs(f(k-1)) > 1.0d250) f(k-1:M+1) = f(k-1:M+1)*1.0d-250
        end do
        j0 = sin(x)/x; j1 = sin(x)/x**2 - cos(x)/x
        if (abs(j0) > abs(j1)) then
           scale = j0/f(0)
        else
           scale = j1/f(1)
        end if
        jv = f(0:L)*scale
      end subroutine j_miller

      subroutine y_up(L, x, yv)
        integer,  intent(in)  :: L
        real(dp), intent(in)  :: x
        real(dp), intent(out) :: yv(0:L)
        integer :: k
        yv(0) = -cos(x)/x
        if (L >= 1) yv(1) = -cos(x)/x**2 - sin(x)/x
        do k = 1, L-1
           yv(k+1) = (2*k + 1)/x*yv(k) - yv(k-1)
        end do
      end subroutine y_up

      subroutine j_up(L, x, jv)
        integer,  intent(in)  :: L
        real(dp), intent(in)  :: x
        real(dp), intent(out) :: jv(0:L)
        integer :: k
        jv(0) = sin(x)/x
        if (L >= 1) jv(1) = sin(x)/x**2 - cos(x)/x
        do k = 1, L-1
           jv(k+1) = (2*k + 1)/x*jv(k) - jv(k-1)
        end do
      end subroutine j_up

      real(dp) function jl(l, x)
        integer,  intent(in) :: l
        real(dp), intent(in) :: x
        real(dp) :: jv(0:l+1)
        call j_miller(l+1, x, jv); jl = jv(l)
      end function jl

      subroutine jl_zeros(l, S, z)
        integer,  intent(in)  :: l, S
        real(dp), intent(out) :: z(S)
        real(dp) :: x, x2, prev, cur, zz, dz, d, jv(0:l+1)
        integer  :: found, it
        found = 0
        x = merge(l + 0.5_dp, 1.0_dp, l > 0); prev = jl(l, x)
        do while (found < S)
           x2 = x + 0.1_dp; cur = jl(l, x2)
           if (sign(1.0_dp, cur) /= sign(1.0_dp, prev)) then
              zz = 0.5_dp*(x + x2)
              do it = 1, 50
                 call j_miller(l+1, zz, jv)
                 if (l > 0) then
                    d = jv(l-1) - (l + 1)/zz*jv(l)
                 else
                    d = -jv(1)
                 end if
                 dz = jv(l)/d; zz = zz - dz
                 if (abs(dz) < 1.0d-15*zz) exit
              end do
              found = found + 1; z(found) = zz
           end if
           x = x2; prev = cur
        end do
      end subroutine jl_zeros
    end module sph_mod

    module swell_mod
      use sph_mod
      implicit none
    contains
      real(dp) function frob(r, l, E)
        real(dp), intent(in) :: r, E
        integer,  intent(in) :: l
        real(dp) :: a, s, p
        integer  :: k
        s = 0.0_dp; a = 1.0_dp; p = 1.0_dp
        do k = 0, 39
           s = s + a*p
           a = -2*E*a/((2*k + 2)*(2*k + 2*l + 3)); p = p*r*r
        end do
        frob = r**(l+1)*s
      end function frob

      real(dp) function simpson(y, h, n)
        integer,  intent(in) :: n
        real(dp), intent(in) :: y(0:n), h
        simpson = h/3*(y(0) + y(n) + 4*sum(y(1:n-1:2)) + 2*sum(y(2:n-2:2)))
      end function simpson

      subroutine shoot(E, l, N, naive, u)
        real(dp), intent(in)  :: E
        integer,  intent(in)  :: l, N
        logical,  intent(in)  :: naive
        real(dp), intent(out) :: u(0:N)
        real(dp) :: h, r(0:N), c(0:N)
        integer  :: j, js
        h = 1.0_dp/N; r = [(j*h, j=0,N)]
        c(0) = 1.0_dp; c(1:N) = 1 + h*h*(2*E - l*(l+1)/r(1:N)**2)/12
        u = 0.0_dp
        if (naive) then
           js = 0; u(1) = h**(l+1)
        else
           js = 1; u(0) = 0.0_dp; u(1) = frob(r(1), l, E); u(2) = frob(r(2), l, E)
        end if
        do j = js+1, N-1
           u(j+1) = ((12 - 10*c(j))*u(j) - c(j-1)*u(j-1))/c(j+1)
        end do
      end subroutine shoot

      subroutine eigen(l, Eex, N, naive, E, u)
        integer,  intent(in)  :: l, N
        real(dp), intent(in)  :: Eex
        logical,  intent(in)  :: naive
        real(dp), intent(out) :: E, u(0:N)
        real(dp) :: a, b, fa, mid
        integer  :: it
        a = 0.85_dp*Eex; b = 1.15_dp*Eex
        call shoot(a, l, N, naive, u); fa = u(N)
        do it = 1, 64
           mid = 0.5_dp*(a + b)
           call shoot(mid, l, N, naive, u)
           if (sign(1.0_dp, u(N)) == sign(1.0_dp, fa)) then
              a = mid; fa = u(N)
           else
              b = mid
           end if
        end do
        E = 0.5_dp*(a + b)
        call shoot(E, l, N, naive, u)
        u = u/sqrt(simpson(u*u, 1.0_dp/N, N))
      end subroutine eigen
    end module swell_mod

    program ch4
      use sph_mod
      use swell_mod
      implicit none
      integer, parameter :: NN = 400
      real(dp) :: jv(0:30), ju(0:30), yv(0:30), z(0:3,4), x, cp, E, u(0:NN), uex(0:NN), Eex, e1(7), e2(7), r
      real(dp) :: xc(3) = [0.5_dp, 3.0_dp, 20.0_dp]
      real(dp), allocatable :: uu(:)
      integer  :: i, k, l, s, Ns(7) = [20, 40, 80, 160, 320, 640, 1280]
      integer  :: llist(6) = [0,0,1,1,2,3], slist(6) = [1,2,1,2,1,1]

      print '(a)', repeat('=',78)
      print '(a)', 'PART A  Spherical Bessel functions (Fortran)'
      print '(a)', repeat('=',78)
      call j_miller(30, 1.0_dp, jv); call j_up(30, 1.0_dp, ju)
      print '(a)', ' j_l(1): upward vs Miller (relative difference)'
      do l = 5, 30, 5
         print '(a,i3,a,es24.15,a,es10.2)', '   l=', l, '  Miller=', jv(l), '  rel.diff upward=', abs(ju(l)/jv(l) - 1)
      end do
      do k = 1, 3
         x = xc(k)
         call j_miller(25, x, jv(0:25)); call y_up(25, x, yv(0:25))
         cp = 0.0_dp
         do l = 1, 25
            cp = max(cp, abs(x*x*(jv(l)*yv(l-1) - jv(l-1)*yv(l)) - 1))
         end do
         print '(a,f5.1,a,es9.1)', ' cross product x=', x, ':  max_l |x^2 (j_l y_{l-1} - j_{l-1} y_l) - 1| = ', cp
      end do
      print '(a,es24.15,a)', ' j_3(1e-4) (series) = ', jl(3, 1.0d-4), '   (exact 9.523809518518520e-15)'
      do l = 0, 3
         call jl_zeros(l, 4, z(l,:))
         print '(a,i1,a,4f16.12)', ' zeros j_', l, ':', z(l,:)
      end do

      print '(/a)', repeat('=',78)
      print '(a)', 'PART B  Spherical infinite well, Numerov, N = 400'
      print '(a)', repeat('=',78)
      print '(a2,a3,a17,a17,a10,a16,a12)', 'l', 's', 'E Numerov', 'z^2/2', '|dE|', 'norm', 'max|u-ue|'
      do k = 1, 6
         l = llist(k); s = slist(k); Eex = z(l,s)**2/2
         call eigen(l, Eex, NN, .false., E, u)
         uex(0) = 0.0_dp
         do i = 1, NN
            r = i/real(NN,dp)
            uex(i) = r*jl(l, z(l,s)*r)*sqrt(2.0_dp)/abs(jl(l+1, z(l,s)))
         end do
         if (sum(u*uex) < 0) u = -u
         print '(i2,i3,2f17.12,es10.1,f16.12,es12.1)', l, s, E, Eex, abs(E - Eex), simpson(u*u, 1.0_dp/NN, NN), &
              maxval(abs(u - uex))
      end do

      open(10, file='ch4_f_conv.dat', status='replace')
      print '(/a)', 'Error of E_{l,1} vs N: naive start | Frobenius values at first nodes'
      do l = 0, 2
         Eex = z(l,1)**2/2
         do i = 1, 7
            allocate(uu(0:Ns(i)))
            call eigen(l, Eex, Ns(i), .true.,  E, uu); e1(i) = abs(E - Eex)
            call eigen(l, Eex, Ns(i), .false., E, uu); e2(i) = abs(E - Eex)
            write(10,'(i3,i6,3es16.7)') l, Ns(i), 1.0_dp/Ns(i), e1(i), e2(i)
            deallocate(uu)
         end do
         print '(a,i1,a,7es9.1)', ' l=', l, ' naive    :', e1
         print '(a,i1,a,7es9.1)', ' l=', l, ' Frobenius:', e2
      end do
      close(10)
    end program ch4

## 4.7 Results, normalisation and verification

**Part A.**

| **l** | **x** | **j_l (Miller)** | **rel. error Miller** | **rel. error upward recurrence** |
|---:|---:|---:|---:|---:|
| 2 | 5 | 0.1347312100851252 | 0 | 0 |
| 5 | 1 | 9.256115861125814e-05 | 1.5e-16 | 4.4e-10 |
| 10 | 2 | 6.825300864974727e-08 | 1.9e-16 | 1.8e-04 |
| 20 | 30 | −0.01471159335342906 | 2.1e-15 | 5.9e-16 |
| 30 | 1 | 5.566831266981347e-43 | 1.4e-16 | 2.2e+66 |
| 3 | 10⁻⁴ | 9.523809518518520e-15 | 0 | 3.5e+11 |

$`y_{l}`$ by upward recurrence is accurate to $`3 \times 10^{- 16}`$ even for $`y_{30}(1) \approx - 2.9 \times 10^{40}`$. The cross product $`x^{2}\left( j_{l}y_{l - 1} - j_{l - 1}y_{l} \right) = 1`$ holds to $`7 \times 10^{- 16}`$ for $`l \leq 25`$ and $`x = 0.5,3,20`$ — an independent check that needs no reference software. Agreement with SciPy `spherical_jn`: $`1.4 \times 10^{- 15}`$. Zeros (e.g. $`z_{1,1} = 4.493409457909`$, $`z_{2,1} = 5.763459196895`$) agree with mpmath to $`\leq 2 \times 10^{- 15}`$.

**Part B** ($`N = 400`$, Frobenius start):

| **l** | **s** | **E Numerov** | **z²/2 (Part A)** | **\|ΔE\|** | **∫u²dr** | **max\|u − u_ex\|** | **⟨r²⟩** | **exact** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 4.934802200474 | 4.934802200545 | 7.1e-11 | 1.000000000000 | 5.2e-11 | 0.282673 | 0.282673 |
| 0 | 2 | 19.739208797098 | 19.739208802179 | 5.1e-09 | 1.000000000000 | 7.6e-12 | 0.320668 | 0.320668 |
| 1 | 1 | 10.095364277786 | 10.095364278213 | 4.3e-10 | 1.000000000000 | 2.3e-11 | 0.374606 | 0.374606 |
| 1 | 2 | 29.839757959217 | 29.839757972055 | 1.3e-08 | 1.000000000000 | 3.0e-10 | 0.347297 | 0.347297 |
| 2 | 1 | 16.608730956157 | 16.608730957134 | 9.8e-10 | 1.000000000000 | 1.1e-10 | 0.438700 | 0.438700 |
| 3 | 1 | 24.415596820069 | 24.415596821810 | 1.7e-09 | 1.000000000000 | 2.5e-10 | 0.486924 | 0.486924 |

(The exact $`\langle r^{2}\rangle`$ was obtained by 50-digit quadrature of $`j_{l}^{2}`$.) Orthogonality between states of equal $`l`$: $`1.5 \times 10^{- 11}`$.

<figure>
<img src="docs/special-functions/media/media/image22.png" style="width:5.83333in;height:2.275in" alt="(a) Numerov u(r) (lines) vs \sqrt2\,r\,j_l(zr)/|j_{l+1}(z)| (dots). (b) Level scheme of the spherical well — the ordering behind the nuclear shell model." />
<figcaption><p>(a) Numerov <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>u</mi><mo stretchy="false" form="prefix">(</mo><mi>r</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">u(r)</annotation></semantics></math> (lines) vs <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msqrt><mn>2</mn></msqrt><mspace width="0.167em"></mspace><mi>r</mi><mspace width="0.167em"></mspace><msub><mi>j</mi><mi>l</mi></msub><mo stretchy="false" form="prefix">(</mo><mi>z</mi><mi>r</mi><mo stretchy="false" form="postfix">)</mo><mi>/</mi><mrow><mo stretchy="true" form="prefix">|</mo><msub><mi>j</mi><mrow><mi>l</mi><mo>+</mo><mn>1</mn></mrow></msub><mo stretchy="false" form="prefix">(</mo><mi>z</mi><mo stretchy="false" form="postfix">)</mo><mo stretchy="true" form="postfix">|</mo></mrow></mrow><annotation encoding="application/x-tex">\sqrt{2}\, r\, j_{l}(zr)/\left| j_{l + 1}(z) \right|</annotation></semantics></math> (dots). (b) Level scheme of the spherical well — the ordering behind the nuclear shell model.</p></figcaption>
</figure>

## 4.8 Error analysis and convergence

<figure>
<img src="docs/special-functions/media/media/image23.png" style="width:5.83333in;height:2.21667in" alt="(a) j_l(1): the upward recurrence loses about one digit per step of l once l&gt;x; Miller does not. (b) j_3(x) from its closed trigonometric form: relative error grows like x^{-7} for small x (the result is \sim x^3, the terms \sim x^{-4})." />
<figcaption><p>(a) <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msub><mi>j</mi><mi>l</mi></msub><mo stretchy="false" form="prefix">(</mo><mn>1</mn><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">j_{l}(1)</annotation></semantics></math>: the upward recurrence loses about one digit per step of <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mi>l</mi><annotation encoding="application/x-tex">l</annotation></semantics></math> once <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>l</mi><mo>&gt;</mo><mi>x</mi></mrow><annotation encoding="application/x-tex">l &gt; x</annotation></semantics></math>; Miller does not. (b) <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msub><mi>j</mi><mn>3</mn></msub><mo stretchy="false" form="prefix">(</mo><mi>x</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">j_{3}(x)</annotation></semantics></math> from its closed trigonometric form: relative error grows like <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msup><mi>x</mi><mrow><mi>−</mi><mn>7</mn></mrow></msup><annotation encoding="application/x-tex">x^{- 7}</annotation></semantics></math> for small <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mi>x</mi><annotation encoding="application/x-tex">x</annotation></semantics></math> (the result is <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mo>∼</mo><msup><mi>x</mi><mn>3</mn></msup></mrow><annotation encoding="application/x-tex">\sim x^{3}</annotation></semantics></math>, the terms <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mo>∼</mo><msup><mi>x</mi><mrow><mi>−</mi><mn>4</mn></mrow></msup></mrow><annotation encoding="application/x-tex">\sim x^{- 4}</annotation></semantics></math>).</p></figcaption>
</figure>

| **N** | **l=0 naive** | **l=0 Frobenius** | **l=1 naive** | **l=1 Frobenius** | **l=2 naive** | **l=2 Frobenius** |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 1.25e-05 | 1.25e-05 | 9.37e-04 | 6.79e-05 | 1.57e-04 | 1.57e-04 |
| 40 | 7.83e-07 | 7.82e-07 | 1.13e-04 | 4.23e-06 | 9.76e-06 | 9.76e-06 |
| 80 | 4.89e-08 | 4.89e-08 | 1.38e-05 | 2.64e-07 | 6.10e-07 | 6.10e-07 |
| 160 | 3.05e-09 | 3.05e-09 | 1.71e-06 | 1.65e-08 | 3.81e-08 | 3.81e-08 |
| 320 | 2.71e-10 | 2.71e-10 | 2.13e-07 | 1.03e-09 | 2.38e-09 | 2.38e-09 |
| 640 | 3.40e-10 | 3.40e-10 | 2.66e-08 | 6.15e-11 | 1.48e-10 | 1.48e-10 |
| 1280 | 6.13e-10 | 6.13e-10 | 3.34e-09 | 1.53e-11 | 1.46e-11 | 8.76e-12 |
| **order** | **3.85** | **3.85** | **3.01** | **4.01** | **3.91** | **4.01** |

<figure>
<img src="docs/special-functions/media/media/image24.png" style="width:4.2in;height:3.43636in" alt="Spherical well: because u = rR is analytic, Frobenius values at the first nodes are enough; only the naive start for l=1 (where \lim_{r\to0}k^2u\neq0) loses one order." />
<figcaption><p>Spherical well: because <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>u</mi><mo>=</mo><mi>r</mi><mi>R</mi></mrow><annotation encoding="application/x-tex">u = rR</annotation></semantics></math> is analytic, Frobenius values at the first nodes are enough; only the naive start for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>l</mi><mo>=</mo><mn>1</mn></mrow><annotation encoding="application/x-tex">l = 1</annotation></semantics></math> (where <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msub><mrow><mi mathvariant="normal">lim</mi><mo>&#8289;</mo></mrow><mrow><mi>r</mi><mo>→</mo><mn>0</mn></mrow></msub><msup><mi>k</mi><mn>2</mn></msup><mi>u</mi><mo>≠</mo><mn>0</mn></mrow><annotation encoding="application/x-tex">\lim_{r \rightarrow 0}k^{2}u \neq 0</annotation></semantics></math>) loses one order.</p></figcaption>
</figure>

Observations:

- For $`l = 0`$ the naive and Frobenius starts coincide: with $`u_{0} = 0`$ the second start value only fixes the scale.
- The $`l = 0`$ error stops decreasing at $`\approx 3 \times 10^{- 10}`$ and then grows: this is the **round-off floor** $`\sim \epsilon N^{2}`$ already met in Exercise 1 of the first course (the eigenvalue is determined by the sign of $`u_{N}`$, which is a small difference of large accumulated quantities).
- **Richardson** ($`l = 1`$): $`E(1/80) = 10.095364013952`$, $`E(1/160) = 10.095364261698`$, $`E_{R} = 10.095364278214`$, error $`7.5 \times 10^{- 13}`$ (direct error on the finer grid: $`1.7 \times 10^{- 8}`$).
- Compared with Chapter 3: same equation type, same method — but the spherical problem has no start fault because the Liouville transformation $`u = rR`$ keeps the solution analytic, whereas $`u = \sqrt{r}R`$ does not.

## 4.9 Exercises

1.  **Rayleigh’s formula.** Derive $`j_{2}`$ and $`y_{2}`$ in closed form from Rayleigh’s formula, and check the cross product $`j_{2}y_{1} - j_{1}y_{2} = x^{- 2}`$ symbolically.
2.  **Where does the upward recurrence fail?** Show that the relative error of upward $`j_{l}(x)`$ grows roughly like $`|y_{l}(x)/j_{l}(x)|\,\epsilon`$ and compare with the table ($`l = 10`$, $`x = 2`$: $`\left| y_{10}/j_{10} \right| = 5 \times 10^{12}`$, so the predicted error is $`\approx 5 \times 10^{- 4}`$; observed $`1.8 \times 10^{- 4}`$).
3.  **Finite spherical well (deuteron model).** For $`V = - V_{0}`$ ($`r < 1`$), $`V_{0} = 20`$, $`l = 0`$, derive the condition $`q\cot q = - \kappa`$, $`q = \sqrt{2\left( V_{0} - |E| \right)}`$, $`\kappa = \sqrt{2|E|}`$, solve it, and reproduce the result with Numerov using the discontinuity treatment of the first course (Problem 2). *Answer:* two bound states, $`E = - 16.3537992`$ and $`E = - 5.9978397`$.
4.  **Shell model.** Using the zeros from Part A, order the levels $`z_{l,s}`$ and compute the cumulative occupancy $`\sum 2(2l + 1)`$. *Answer:* $`1s(3.142),1p(4.493),1d(5.763),2s(6.283),1f(6.988),2p(7.725),1g(8.183),2d(9.095),1h(9.356),3s(9.425)`$; occupancies 2, 8, 18, 20, 34, 40, 58, 68, 90, 92.
5.  **Partial-wave check.** Verify numerically $`\sum_{l = 0}^{L}(2l + 1)j_{l}(x)^{2} \rightarrow 1`$ as $`L \rightarrow \infty`$ (DLMF §10.60) for $`x = 5`$ and $`x = 30`$; how large must $`L`$ be? *Answer:* the terms decay rapidly once $`l > x`$: for $`x = 5`$ the defect $`1 - \sum`$ is $`2 \times 10^{- 7}`$ at $`L = 10`$ and $`10^{- 14}`$ at $`L = 15`$; for $`x = 30`$ it is $`1.3 \times 10^{- 4}`$ at $`L = 35`$, $`5 \times 10^{- 8}`$ at $`L = 40`$ and at round-off level for $`L = 50`$.
