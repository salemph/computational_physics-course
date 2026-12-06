# Chapter 2 — Legendre functions and the angular Schrödinger equation

## 2.1 The function

The **associated Legendre equation** (DLMF §14.2)

$$
\left( 1 - x^{2} \right)\, y'' - 2x\, y' + \left\lbrack l(l + 1) - \frac{m^{2}}{1 - x^{2}} \right\rbrack y = 0
$$python

has, for integer $`0 \leq m \leq l`$, the solution bounded on $`\lbrack - 1,1\rbrack`$

$$
P_{l}^{m}(x) = ( - 1)^{m}\left( 1 - x^{2} \right)^{m/2}\frac{d^{m}}{dx^{m}}P_{l}(x),\quad\quad P_{l}(x) = \frac{1}{2^{l}l!}\frac{d^{l}}{dx^{l}}\left( x^{2} - 1 \right)^{l}\mspace{6mu}\mspace{6mu}\text{(Rodrigues)}
$$python

(the factor $`( - 1)^{m}`$ is the Condon–Shortley phase, used by the DLMF, mpmath and SciPy). Main properties (DLMF §14.7, §14.10, §14.17, §18.3, §18.9; Arfken et al. 2013, ch. 15; Lebedev 1965, ch. 7):

- Bonnet recurrence: $`(l + 1)P_{l + 1} = (2l + 1)xP_{l} - lP_{l - 1}`$, and $`P_{l}'(x) = l\,\left\lbrack xP_{l} - P_{l - 1} \right\rbrack/\left( x^{2} - 1 \right)`$.
- Orthogonality: $`\int_{- 1}^{1}P_{l}^{m}P_{l'}^{m}\, dx = \frac{2}{2l + 1}\frac{(l + m)!}{(l - m)!}\,\delta_{ll'}`$.
- Explicit sum: $`P_{l}(x) = 2^{- l}\sum_{k}^{}( - 1)^{k}\binom{l}{k}\binom{2l - 2k}{l}x^{l - 2k}`$.
- Generating function: $`\left( 1 - 2xt + t^{2} \right)^{- 1/2} = \sum_{l}^{}P_{l}(x)t^{l}`$.
- Spherical harmonics: $`Y_{lm}(\theta,\phi) = {\bar{P}}_{l}^{m}\left( \cos\theta \right)\, e^{im\phi}/\sqrt{2\pi}`$ with the orthonormal functions $`{\bar{P}}_{l}^{m} = \sqrt{\frac{2l + 1}{2}\frac{(l - m)!}{(l + m)!}}\, P_{l}^{m}`$ (DLMF §14.30).

**Overflow-free normalised recurrence** (used in both codes): with $`s = \sqrt{1 - x^{2}}`$,

$$
{\bar{P}}_{0}^{0} = \frac{1}{\sqrt{2}},\quad{\bar{P}}_{m}^{m} = - \sqrt{\frac{2m + 1}{2m}}\, s\,{\bar{P}}_{m - 1}^{m - 1},\quad{\bar{P}}_{m + 1}^{m} = \sqrt{2m + 3}\, x\,{\bar{P}}_{m}^{m},\quad{\bar{P}}_{l}^{m} = a_{l}\left( x{\bar{P}}_{l - 1}^{m} - \frac{{\bar{P}}_{l - 2}^{m}}{a_{l - 1}} \right),\ a_{l} = \sqrt{\frac{4l^{2} - 1}{l^{2} - m^{2}}}.
$$python

No factorials appear, so arbitrarily large $`l,m`$ can be handled (the textbook form starts with $`(2m - 1)!!`$, which overflows for $`m \gtrsim 150`$).

<figure>
<img src="docs/special-functions/media/media/image11.png" style="width:5.83333in;height:2.21667in" alt="Legendre polynomials and orthonormal associated Legendre functions." />
<figcaption aria-hidden="true"><p>Legendre polynomials and orthonormal associated Legendre functions.</p></figcaption>
</figure>

## 2.2 The physics: the angular equation

For any central potential, $`\psi = R(r)\Theta(\theta)e^{im\phi}`$ and the polar part satisfies

$$
- \frac{1}{\sin\theta}\frac{d}{d\theta}\left( \sin\theta\frac{d\Theta}{d\theta} \right) + \frac{m^{2}}{\sin^{2}\theta}\Theta = \lambda\,\Theta,
$$python

i.e. the eigenvalue problem of $`{\hat{L}}^{2}`$. Regularity at both poles quantises $`\lambda = l(l + 1)`$, $`l = |m|,|m| + 1,\ldots`$, with $`\Theta = {\bar{P}}_{l}^{m}\left( \cos\theta \right)`$ (Messiah 1961, App. B; Sakurai & Napolitano 2017, §3.6). The same equation is the Schrödinger equation of the **rigid rotor** (diatomic molecule) with $`E = \lambda/2I`$. Exact checks: $`\langle\cos^{2}\theta\rangle = \frac{2l(l + 1) - 2m^{2} - 1}{(2l - 1)(2l + 3)}`$, parity $`\Theta(\pi - \theta) = ( - 1)^{l + m}\Theta(\theta)`$.

## 2.3 Analytical scheme

**Part A.** Bonnet recurrence (stable forwards); explicit sum for comparison; normalised recurrence for $`{\bar{P}}_{l}^{m}`$; Gauss–Legendre nodes by Newton from Tricomi’s guesses $`\cos\left( \pi\left( i - \frac{1}{4} \right)/\left( n + \frac{1}{2} \right) \right)`$, weights $`w_{i} = 2/\left\lbrack \left( 1 - x_{i}^{2} \right)P_{n}'\left( x_{i} \right)^{2} \right\rbrack`$.

**Part B.** Liouville transform $`u = \sqrt{\sin\theta}\,\Theta`$:

$$
u'' + \left\lbrack \lambda + \frac{1}{4} + \frac{\frac{1}{4} - m^{2}}{\sin^{2}\theta} \right\rbrack u = 0,\quad\quad u \sim \theta^{m + 1/2}\ (\theta \rightarrow 0),\quad\quad\int_{0}^{\pi}u^{2}\, d\theta = \int_{0}^{\pi}\Theta^{2}\sin\theta\, d\theta.
$$python

- Grid $`\theta_{j} = j\pi/N`$, $`N`$ even; $`c_{j} = 1 + h^{2}k_{j}^{2}/12`$.
- Frobenius series $`u = \theta^{m + 1/2}\sum_{k}^{}a_{k}\theta^{2k}`$ with $`1/\sin^{2}\theta = \sum_{j}^{}b_{j}\theta^{2j - 2}`$ ($`b = 1,\frac{1}{3},\frac{1}{15},\frac{2}{189},\frac{1}{675},\ldots`$):

$$
2k(2k + 2m)\, a_{k} = - \left( \lambda + \frac{1}{4} \right)\, a_{k - 1} - \left( \frac{1}{4} - m^{2} \right)\sum_{j \geq 1}^{}b_{j}a_{k - j}.
$$

- Two-sided shooting from **both poles** (the problem is symmetric), matched at $`\theta = \pi/2`$ with the discrete Wronskian $`D(\lambda)`$; bracket $`\left\lbrack l^{2} - \frac{1}{2},\ l^{2} + 2l + \frac{3}{2} \right\rbrack`$, 64 bisections.
- Start either at the first two nodes or at fixed $`\theta_{s} = 0.4`$.

## 2.4 Logic chart

<figure>
<img src="docs/special-functions/media/media/image12.png" style="width:2.91667in;height:5.18864in" alt="Logic chart of the angular-equation program." />
<figcaption aria-hidden="true"><p>Logic chart of the angular-equation program.</p></figcaption>
</figure>

## 2.5 Python 3 code

File: `ch2_legendre_rotor.py`

    #!/usr/bin/env python3
    """
    Chapter 2 -- LEGENDRE FUNCTIONS and the ANGULAR SCHROEDINGER EQUATION (Numerov)
    ===============================================================================
    Part A : Legendre polynomials P_l(x) and associated functions P_l^m(x)
             * Bonnet recurrence for P_l                      DLMF §14.10, §18.9
             * normalised associated functions  Pbar_l^m  by the stable
               recurrence in l (no factorials, no overflow)    DLMF §14.10, §14.7
             * explicit sum for P_l                            DLMF §18.5 (cancellation)
             * Gauss-Legendre nodes and weights (Newton)       DLMF §3.5(v)
             * verification: orthonormality, mpmath reference, scipy lpmv
             * error analysis: sum vs recurrence, unnormalised overflow,
               Gauss-Legendre vs trapezoid convergence
    Part B : angular equation (rigid rotor, hbar = I = 1, E = lambda/2)
             -(1/sin t) d/dt (sin t dTheta/dt) + m^2/sin^2 t Theta = lambda Theta
             Liouville transform  u = sqrt(sin t) Theta :
             u'' + [ lambda + 1/4 + (1/4 - m^2)/sin^2 t ] u = 0 ,  u ~ t^{m+1/2}
             exact lambda = l(l+1), Theta = Pbar_l^m(cos t)
             Numerov, two-sided shooting from both poles, Frobenius start,
             Wronskian matching at t = pi/2
             * verification: normalisation int u^2 dt = 1, comparison with Pbar_l^m,
               <cos^2 t>, parity, orthogonality
             * error analysis: start at first nodes (order 2m!) vs fixed t_s (order 4)
    Outputs: tables + ch2_functions.png, ch2_partA_errors.png, ch2_rotor.png, ch2_convergence.png
    """
    import numpy as np
    from math import lgamma, exp, comb
    import mpmath as mp
    from scipy.special import lpmv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#7a5cd6"]
    mp.mp.dps = 50


    def style(ax):
        ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25, which="both")


    # ============================================================ PART A
    def legendre_rec(L, x):
        """P_0..P_L(x) by Bonnet:  (l+1) P_{l+1} = (2l+1) x P_l - l P_{l-1}"""
        x = np.asarray(x, float)
        P = np.zeros((L + 1,) + x.shape); P[0] = 1.0
        if L >= 1: P[1] = x
        for l in range(1, L):
            P[l + 1] = ((2 * l + 1) * x * P[l] - l * P[l - 1]) / (l + 1)
        return P


    def legendre_sum(l, x):
        """explicit sum  P_l = 2^-l sum_k (-1)^k C(l,k) C(2l-2k,l) x^{l-2k}"""
        x = np.asarray(x, float)
        return sum((-1) ** k * comb(l, k) * comb(2 * l - 2 * k, l) * x ** (l - 2 * k)
                   for k in range(l // 2 + 1)) / 2.0 ** l


    def plm_bar(L, m, x):
        """orthonormal associated Legendre functions Pbar_l^m(x), l = m..L
           (int_{-1}^{1} Pbar^2 dx = 1, Condon-Shortley phase included)
           Pbar_m^m     = -sqrt((2m+1)/(2m)) sqrt(1-x^2) Pbar_{m-1}^{m-1},  Pbar_0^0 = 1/sqrt 2
           Pbar_{m+1}^m = sqrt(2m+3) x Pbar_m^m
           Pbar_l^m     = a_l ( x Pbar_{l-1}^m - Pbar_{l-2}^m / a_{l-1} ),
                          a_l = sqrt((4l^2-1)/(l^2-m^2))"""
        x = np.asarray(x, float)
        s = np.sqrt(np.maximum(1 - x * x, 0.0))
        p = np.full_like(x, 1 / np.sqrt(2.0))
        for k in range(1, m + 1):
            p = -np.sqrt((2 * k + 1) / (2 * k)) * s * p
        out = np.zeros((L + 1,) + x.shape)
        out[m] = p
        if L > m:
            out[m + 1] = np.sqrt(2 * m + 3) * x * p
        a = lambda l: np.sqrt((4 * l * l - 1) / (l * l - m * m))
        for l in range(m + 2, L + 1):
            out[l] = a(l) * (x * out[l - 1] - out[l - 2] / a(l - 1))
        return out


    def plm_unnorm(L, m, x):
        """textbook unnormalised recurrence (starts with (2m-1)!!: overflows for large m)"""
        x = np.asarray(x, float)
        with np.errstate(all="ignore"):
            dfact = np.prod(np.arange(1, 2 * m, 2, dtype=float)) if m > 0 else 1.0
            out = np.zeros((L + 1,) + x.shape)
            out[m] = (-1) ** m * dfact * (1 - x * x) ** (m / 2)
            if L > m: out[m + 1] = x * (2 * m + 1) * out[m]
            for l in range(m + 1, L):
                out[l + 1] = ((2 * l + 1) * x * out[l] - (l + m) * out[l - 1]) / (l - m + 1)
        return out


    def gauss_legendre(n, tol=1e-15):
        """Newton on P_n with the Tricomi initial guesses cos(pi (i-1/4)/(n+1/2))"""
        x = np.zeros(n); w = np.zeros(n)
        for i in range(n):
            z = np.cos(np.pi * (i + 0.75) / (n + 0.5))
            for _ in range(100):
                P = legendre_rec(n, np.array([z]))[:, 0]
                dP = n * (z * P[n] - P[n - 1]) / (z * z - 1)
                dz = P[n] / dP; z -= dz
                if abs(dz) < tol: break
            P = legendre_rec(n, np.array([z]))[:, 0]
            dP = n * (z * P[n] - P[n - 1]) / (z * z - 1)
            x[i], w[i] = z, 2 / ((1 - z * z) * dP * dP)
        return x[::-1], w[::-1]


    def partA():
        print("=" * 78)
        print("PART A  Legendre polynomials and associated Legendre functions")
        print("=" * 78)
        print("P_l(x): Bonnet recurrence vs explicit sum vs mpmath (50 digits)")
        print(f"{'l':>4} {'x':>6} {'recurrence':>24} {'mpmath':>24} {'rel.err rec':>12} {'rel.err sum':>12}")
        for l, x in ((10, 0.3), (40, 0.3), (60, 0.05), (100, 0.9)):
            ref = float(mp.legendre(l, x))
            r = legendre_rec(l, np.array([x]))[l, 0]; s = legendre_sum(l, np.array([x]))[0]
            print(f"{l:4d} {x:6.2f} {r:24.15e} {ref:24.15e} {abs(r-ref)/abs(ref):12.2e} {abs(s-ref)/abs(ref):12.2e}")
        print("\nNormalised Pbar_l^m vs unnormalised recurrence vs mpmath, x = 0.5")
        for l, m in ((5, 2), (30, 10), (120, 100), (200, 180)):
            nrm = mp.sqrt((2 * l + 1) / mp.mpf(2) * mp.factorial(l - m) / mp.factorial(l + m))
            ref = nrm * mp.legenp(l, m, 0.5)                     # mpmath includes (-1)^m
            pb = plm_bar(l, m, np.array([0.5]))[l, 0]
            pu = plm_unnorm(l, m, np.array([0.5]))[l, 0]
            pu_n = float(nrm) * pu if np.isfinite(pu) else np.nan
            print(f"  l={l:3d} m={m:3d}: Pbar = {pb: .15e}  mpmath = {float(ref): .15e}  rel.err {abs(pb-float(ref))/abs(float(ref)):.1e}"
                  f"   unnormalised: {'overflow (inf)' if not np.isfinite(pu) else f'{pu_n: .6e}'}")
        xg, wg = gauss_legendre(30)
        P = plm_bar(20, 3, xg)[3:]
        G = (P * wg) @ P.T
        print(f"\northonormality of Pbar_l^3, l=3..20, 30-point Gauss-Legendre: max|G-I| = {np.max(abs(G-np.eye(len(G)))):.1e}")
        ls = np.arange(3, 21)
        scip = np.array([lpmv(3, l, xg) * np.sqrt((2 * l + 1) / 2 * exp(lgamma(l - 2) - lgamma(l + 4))) for l in ls])
        print(f"agreement with scipy lpmv (normalised): {np.max(abs(P - scip)):.1e}")
        print(f"30-point rule: sum w = {wg.sum():.15f}, int x^58 dx exact? err = {abs(wg@xg**58 - 2/59):.1e}")

        # error data
        xx = np.linspace(-0.999, 0.999, 400)
        ref40 = np.array([float(mp.legendre(40, x)) for x in xx])
        e_rec = abs(legendre_rec(40, xx)[40] - ref40) / (abs(ref40) + 1e-3)
        e_sum = abs(legendre_sum(40, xx) - ref40) / (abs(ref40) + 1e-3)
        ns = np.arange(2, 41, 2)
        tests = {r"$e^x$": (np.exp, np.e - 1 / np.e), r"$1/(1+25x^2)$": (lambda x: 1 / (1 + 25 * x * x), 0.4 * np.arctan(5)),
                 r"$|x|^3$": (lambda x: abs(x) ** 3, 0.5)}
        eg = {k: [] for k in tests}; et = []
        for n in ns:
            xq, wq = gauss_legendre(n)
            for k, (f, ex) in tests.items():
                eg[k].append(abs(wq @ f(xq) - ex) + 1e-18)
            xt = np.linspace(-1, 1, n); ht = xt[1] - xt[0]
            ft = np.exp(xt); et.append(abs(ht * (ft.sum() - 0.5 * (ft[0] + ft[-1])) - (np.e - 1 / np.e)))
        print("\nGauss-Legendre quadrature errors (n nodes):")
        for i, n in enumerate(ns):
            if n in (2, 4, 8, 12, 20, 40):
                print(f"  n={n:2d}: " + "  ".join(f"{k.strip('$')}: {eg[k][i]:.1e}" for k in tests) + f"   trapezoid e^x: {et[i]:.1e}")

        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        x = np.linspace(-1, 1, 500)
        P = legendre_rec(5, x)
        for l in range(6):
            ax[0].plot(x, P[l], color=C[l], lw=2, label=f"$P_{l}$")
        ax[0].set(xlabel="x", title=r"(a) Legendre polynomials $P_l(x)$")
        ax[0].legend(frameon=False, fontsize=8, ncol=3)
        for i, (l, m) in enumerate(((2, 0), (2, 1), (2, 2), (4, 2), (6, 3))):
            ax[1].plot(x, plm_bar(l, m, x)[l], color=C[i], lw=2, label=fr"$\bar P_{l}^{{{m}}}$")
        ax[1].set(xlabel="x", title=r"(b) Orthonormal associated functions $\bar P_l^m(x)$")
        ax[1].legend(frameon=False, fontsize=8, ncol=3)
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch2_functions.png", dpi=170)

        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        ax[0].semilogy(xx, e_sum + 1e-18, color=C[1], lw=1.2, label="explicit sum")
        ax[0].semilogy(xx, e_rec + 1e-18, color=C[0], lw=1.2, label="Bonnet recurrence")
        ax[0].set(xlabel="x", ylabel="error / (|P|+10$^{-3}$)", title=r"(a) $P_{40}(x)$ vs 50-digit reference")
        ax[0].legend(frameon=False, fontsize=8)
        for i, k in enumerate(tests):
            ax[1].semilogy(ns, eg[k], "o-", color=C[i], lw=2, ms=4, label=f"Gauss–Legendre, {k}")
        ax[1].semilogy(ns, et, "s--", color="#888888", lw=1.5, ms=4, label=r"trapezoid, $e^x$")
        ax[1].set(ylim=(1e-17, 1), xlabel="number of nodes n", ylabel="absolute error", title=r"(b) $\int_{-1}^{1} f\,dx$: quadrature convergence")
        ax[1].legend(frameon=False, fontsize=7)
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch2_partA_errors.png", dpi=170)


    # ============================================================ PART B
    INV_SIN2 = [1.0, 1 / 3, 1 / 15, 2 / 189, 1 / 675, 2 / 10395, 1382 / 58046625, 4 / 1403325]


    def frobenius(t, m, lam, nterm=24):
        """u = t^{m+1/2} sum a_k t^{2k};  1/sin^2 t = sum b_j t^{2j-2}
           2k(2k+2m) a_k = -(1/4-m^2) sum_{j>=1} b_j a_{k-j} - (lam+1/4) a_{k-1}"""
        q = 0.25 - m * m; L = lam + 0.25
        b = INV_SIN2 + [0.0] * nterm   # higher b_j negligible for t <= 0.5 at double precision
        a = [1.0]
        for k in range(1, nterm):
            s = -L * a[k - 1] - q * sum(b[j] * a[k - j] for j in range(1, k + 1))
            a.append(s / (2 * k * (2 * k + 2 * m)))
        t = np.asarray(t, float)
        return t ** (m + 0.5) * sum(ak * t ** (2 * k) for k, ak in enumerate(a))


    def simpson(y, h):
        return h / 3 * (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum())


    def shoot(lam, m, N, ts):
        """N even; grid t_j = j pi/N.  ts = start angle (0 -> first nodes)."""
        h = np.pi / N; t = h * np.arange(N + 1); t[N] = np.pi
        k2 = np.zeros(N + 1)
        k2[1:N] = lam + 0.25 + (0.25 - m * m) / np.sin(t[1:N]) ** 2
        c = 1 + h * h * k2 / 12
        js = max(1, int(ts / h + 0.5))
        M = N // 2
        pL = np.zeros(N + 1); pL[:js + 2] = frobenius(t[:js + 2], m, lam)
        for n in range(js + 1, M + 1):
            pL[n + 1] = ((12 - 10 * c[n]) * pL[n] - c[n - 1] * pL[n - 1]) / c[n + 1]
        pR = np.zeros(N + 1); pR[N - js - 1:] = frobenius(np.maximum(np.pi - t[N - js - 1:], 0.0), m, lam)
        for n in range(N - js - 1, M - 1, -1):
            pR[n - 1] = ((12 - 10 * c[n]) * pR[n] - c[n + 1] * pR[n + 1]) / c[n - 1]
        sL = np.max(abs(pL[:M + 2])); sR = np.max(abs(pR[M - 1:]))
        pL /= sL; pR /= sR
        D = pL[M + 1] * pR[M] - pL[M] * pR[M + 1]
        # glue at M+1 or M, whichever is larger in |pR| (odd states vanish at pi/2)
        j = M if abs(pR[M]) > abs(pR[M + 1]) else M + 1
        u = np.concatenate([pL[:j + 1], pR[j + 1:] * pL[j] / pR[j]])
        return D, u, t


    def eigen(l, m, N, ts=0.4):
        lex = l * (l + 1)
        a, b = lex - l - 0.5, lex + l + 1.5            # brackets only lambda = l(l+1)
        fa = shoot(a, m, N, ts)[0]
        assert np.sign(fa) != np.sign(shoot(b, m, N, ts)[0])
        for _ in range(64):
            mid = 0.5 * (a + b); fm = shoot(mid, m, N, ts)[0]
            if np.sign(fm) == np.sign(fa): a, fa = mid, fm
            else: b = mid
        lam = 0.5 * (a + b)
        _, u, t = shoot(lam, m, N, ts)
        h = t[1]
        u /= np.sqrt(simpson(u * u, h))
        ex = np.sqrt(np.abs(np.sin(t))) * plm_bar(l, m, np.cos(t))[l]
        if np.dot(u, ex) < 0: u = -u
        return lam, u, t, ex


    def partB():
        print("\n" + "=" * 78)
        print("PART B  Angular equation / rigid rotor: Numerov in theta, N = 400 (h = pi/400), t_s = 0.4")
        print("=" * 78)
        # scan to show the spectrum for m = 1
        N = 400
        lg = np.linspace(0.05, 45, 900)
        D = np.array([shoot(L, 1, N, 0.4)[0] for L in lg])
        roots = [0.5 * (lg[i] + lg[i + 1]) for i in np.where(np.sign(D[:-1]) != np.sign(D[1:]))[0]]
        print("  scan m=1: sign changes of D(lambda) near " + ", ".join(f"{r:.2f}" for r in roots) + "  (exact 2, 6, 12, 20, 30, 42)")
        print(f"\n{'l':>2} {'m':>2} {'lambda Numerov':>18} {'l(l+1)':>7} {'|dlam|':>9} {'norm':>15} {'max|u-u_ex|':>12} {'<cos^2>':>10} {'exact':>10}")
        store = {}
        for (l, m) in ((0, 0), (1, 0), (2, 0), (1, 1), (2, 1), (3, 1), (2, 2), (3, 2), (5, 3)):
            lam, u, t, ex = eigen(l, m, N)
            h = t[1]
            c2 = simpson(u * u * np.cos(t) ** 2, h)
            c2ex = (2 * l * (l + 1) - 2 * m * m - 1) / ((2 * l - 1) * (2 * l + 3))
            store[l, m] = (u, t, ex)
            print(f"{l:2d} {m:2d} {lam:18.12f} {l*(l+1):7d} {abs(lam-l*(l+1)):9.1e} {simpson(u*u,h):15.12f} {np.max(abs(u-ex)):12.1e} {c2:10.7f} {c2ex:10.7f}")
        ov = max(abs(simpson(store[a, 1][0] * store[b, 1][0], np.pi / N)) for a in (1, 2, 3) for b in (1, 2, 3) if a < b)
        print(f"  orthogonality m=1: max |<u_l|u_l'>| = {ov:.1e};   parity u(pi-t) = (-1)^(l+m) u(t): "
              f"max err {max(np.max(abs(store[l,m][0][::-1] - (-1)**(l+m)*store[l,m][0])) for (l,m) in store):.1e}")

        Ns = np.array([20, 40, 80, 160, 320, 640, 1280])
        hs = np.pi / Ns
        err = {}
        for m, l in ((0, 2), (1, 2), (2, 3)):
            for ts, lab in ((0.0, "first nodes"), (0.4, "t_s = 0.4")):
                err[m, lab] = [abs(eigen(l, m, N, ts)[0] - l * (l + 1)) for N in Ns]
        print("\nEigenvalue error vs h: Frobenius start at first two grid nodes  vs  at fixed t_s = 0.4")
        print(f"{'N':>6} {'h':>8}" + "".join(f" {'m=%d nodes' % m:>12} {'m=%d t_s' % m:>11}" for m in (0, 1, 2)))
        for i, N in enumerate(Ns):
            print(f"{N:6d} {hs[i]:8.5f}" + "".join(f" {err[m,'first nodes'][i]:12.2e} {err[m,'t_s = 0.4'][i]:11.2e}" for m in (0, 1, 2)))
        for m in (0, 1, 2):
            for lab in ("first nodes", "t_s = 0.4"):
                e = np.array(err[m, lab]); ok = e > 1e-12
                print(f"  m={m} {lab:12s}: observed order {np.polyfit(np.log(hs[ok][1:6]), np.log(e[ok][1:6]), 1)[0]:.2f}")

        fig, ax = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1.5, 1]})
        for i, (l, m) in enumerate(((0, 0), (1, 0), (2, 0), (2, 1), (3, 2))):
            u, t, ex = store[l, m]
            ax[0].plot(t, u, color=C[i], lw=2, label=f"l={l}, m={m}")
            ax[0].plot(t[::16], ex[::16], "o", ms=2.5, color="#333333")
        ax[0].set(xlabel=r"$\theta$", ylabel=r"$u(\theta)=\sqrt{\sin\theta}\,\Theta(\theta)$",
                  title=r"(a) Numerov (lines) vs $\sqrt{\sin\theta}\,\bar P_l^m(\cos\theta)$ (dots)")
        ax[0].legend(frameon=False, fontsize=7, ncol=2)
        th = np.linspace(0, 2 * np.pi, 400)
        for i, (l, m) in enumerate(((1, 0), (2, 0), (2, 1), (3, 2))):
            rr = abs(plm_bar(l, m, np.cos(th))[l]) ** 2
            ax[1].plot(rr * np.sin(th), rr * np.cos(th), color=C[i], lw=2, label=fr"$|Y_{{{l}{m}}}|^2$")
        ax[1].set_aspect("equal"); ax[1].set(xlabel="x-z plane", title=r"(b) Polar plots of $|\bar P_l^m(\cos\theta)|^2$")
        ax[1].legend(frameon=False, fontsize=7, loc="center left", bbox_to_anchor=(1.0, 0.5))
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch2_rotor.png", dpi=170)

        fig, ax = plt.subplots(figsize=(6.6, 4.2))
        for i, m in enumerate((0, 1, 2)):
            ax.loglog(hs, err[m, "first nodes"], "s--", color=C[i], lw=1.5, ms=5, label=f"m={m}: start at first nodes")
            ax.loglog(hs, err[m, "t_s = 0.4"], "o-", color=C[i], lw=2, ms=5, label=fr"m={m}: Frobenius start at $\theta_s$=0.4")
        ax.loglog(hs, err[1, "t_s = 0.4"][0] * (hs / hs[0]) ** 4, ":", color="#888888", label=r"$\propto h^4$")
        ax.loglog(hs, err[1, "first nodes"][0] * (hs / hs[0]) ** 2, "-.", color="#888888", label=r"$\propto h^2$")
        ax.set(xlabel=r"$h=\pi/N$", ylabel=r"$|\lambda-l(l+1)|$", title="Angular equation: the order of convergence is $\\min(4, 2m)$\nunless the start is moved away from the pole")
        ax.legend(frameon=False, fontsize=7); style(ax)
        fig.tight_layout(); fig.savefig("ch2_convergence.png", dpi=170)


    if __name__ == "__main__":
        partA(); partB()

## 2.6 Fortran 2008 code

File: `ch2_legendre_rotor.f90`

    !=======================================================================
    ! Chapter 2 -- LEGENDRE FUNCTIONS and the ANGULAR EQUATION  (Fortran 2008)
    ! Part A: P_l by Bonnet recurrence vs explicit sum, orthonormal associated
    !         functions Pbar_l^m by the stable l-recurrence, Gauss-Legendre
    !         rule by Newton, orthonormality and quadrature-error checks
    ! Part B: u = sqrt(sin t) Theta,  u'' + [lam + 1/4 + (1/4-m^2)/sin^2 t] u = 0
    !         Numerov from both poles, Frobenius start at t_s (or first nodes),
    !         Wronskian matching at t = pi/2, lam = l(l+1)
    ! Output: screen tables + ch2_f_conv.dat
    ! Compile: gfortran -O2 -o ch2 ch2_legendre_rotor.f90 && ./ch2
    !=======================================================================
    module legendre_mod
      implicit none
      integer,  parameter :: dp = kind(1.0d0)
      real(dp), parameter :: pi = 3.141592653589793238_dp
    contains
      subroutine leg_rec(L, x, P)
        integer,  intent(in)  :: L
        real(dp), intent(in)  :: x
        real(dp), intent(out) :: P(0:L)
        integer :: k
        P(0) = 1.0_dp
        if (L >= 1) P(1) = x
        do k = 1, L-1
           P(k+1) = ((2*k + 1)*x*P(k) - k*P(k-1))/(k + 1)
        end do
      end subroutine leg_rec

      real(dp) function leg_sum(l, x)                 ! explicit sum (cancellation)
        integer,  intent(in) :: l
        real(dp), intent(in) :: x
        integer :: k
        leg_sum = 0.0_dp
        do k = 0, l/2
           leg_sum = leg_sum + (-1)**k*exp(log_gamma(l+1.0_dp) - log_gamma(k+1.0_dp) - log_gamma(l-k+1.0_dp) &
                     + log_gamma(2*l-2*k+1.0_dp) - log_gamma(l+1.0_dp) - log_gamma(l-2*k+1.0_dp))*x**(l-2*k)
        end do
        leg_sum = leg_sum/2.0_dp**l
      end function leg_sum

      ! orthonormal associated Legendre functions Pbar_l^m, l = m..L
      subroutine plm_bar(L, m, x, P)
        integer,  intent(in)  :: L, m
        real(dp), intent(in)  :: x
        real(dp), intent(out) :: P(0:L)
        real(dp) :: s, p0, al, alm1
        integer  :: k
        P = 0.0_dp
        s = sqrt(max(1.0_dp - x*x, 0.0_dp))
        p0 = 1.0_dp/sqrt(2.0_dp)
        do k = 1, m
           p0 = -sqrt((2*k + 1.0_dp)/(2*k))*s*p0
        end do
        P(m) = p0
        if (L > m) P(m+1) = sqrt(2*m + 3.0_dp)*x*p0
        do k = m+2, L
           al   = sqrt((4.0_dp*k*k - 1)/(real(k,dp)**2 - m*m))
           alm1 = sqrt((4.0_dp*(k-1)**2 - 1)/(real(k-1,dp)**2 - m*m))
           P(k) = al*(x*P(k-1) - P(k-2)/alm1)
        end do
      end subroutine plm_bar

      subroutine gauss_legendre(n, x, w)
        integer,  intent(in)  :: n
        real(dp), intent(out) :: x(n), w(n)
        real(dp) :: z, dz, P(0:n), dPn
        integer  :: i, it
        do i = 1, n
           z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
           do it = 1, 100
              call leg_rec(n, z, P)
              dPn = n*(z*P(n) - P(n-1))/(z*z - 1)
              dz = P(n)/dPn; z = z - dz
              if (abs(dz) < 1.0d-15) exit
           end do
           call leg_rec(n, z, P)
           dPn = n*(z*P(n) - P(n-1))/(z*z - 1)
           x(n+1-i) = z; w(n+1-i) = 2/((1 - z*z)*dPn*dPn)
        end do
      end subroutine gauss_legendre
    end module legendre_mod

    module rotor_mod
      use legendre_mod
      implicit none
      real(dp), parameter :: b(0:7) = [1.0_dp, 1/3.0_dp, 1/15.0_dp, 2/189.0_dp, 1/675.0_dp, &
                                       2/10395.0_dp, 1382/58046625.0_dp, 4/1403325.0_dp]
    contains
      real(dp) function frob(t, m, lam)                ! u = t^{m+1/2} sum a_k t^{2k}
        real(dp), intent(in) :: t, lam
        integer,  intent(in) :: m
        real(dp) :: a(0:23), s, q, LL
        integer  :: k, j
        q = 0.25_dp - m*m; LL = lam + 0.25_dp
        a(0) = 1.0_dp
        do k = 1, 23
           s = -LL*a(k-1)
           do j = 1, min(k, 7)
              s = s - q*b(j)*a(k-j)
           end do
           a(k) = s/(2*k*(2*k + 2*m))
        end do
        s = 0.0_dp
        do k = 0, 23
           s = s + a(k)*t**(2*k)
        end do
        frob = t**(m + 0.5_dp)*s
      end function frob

      real(dp) function simpson(y, h, n)
        integer,  intent(in) :: n
        real(dp), intent(in) :: y(0:n), h
        simpson = h/3*(y(0) + y(n) + 4*sum(y(1:n-1:2)) + 2*sum(y(2:n-2:2)))
      end function simpson

      subroutine shoot(lam, m, N, ts, D, u)
        real(dp), intent(in)  :: lam, ts
        integer,  intent(in)  :: m, N
        real(dp), intent(out) :: D, u(0:N)
        real(dp) :: h, t(0:N), c(0:N), pL(0:N), pR(0:N), sL, sR
        integer  :: j, js, Mm, jg
        h = pi/N; t = [(j*h, j=0,N)]; t(N) = pi
        c = 1.0_dp
        c(1:N-1) = 1 + h*h*(lam + 0.25_dp + (0.25_dp - m*m)/sin(t(1:N-1))**2)/12
        js = max(1, nint(ts/h)); Mm = N/2
        pL = 0.0_dp; pR = 0.0_dp
        do j = 0, js+1
           pL(j) = frob(t(j), m, lam); pR(N-j) = frob(t(j), m, lam)
        end do
        do j = js+1, Mm
           pL(j+1) = ((12 - 10*c(j))*pL(j) - c(j-1)*pL(j-1))/c(j+1)
        end do
        do j = N-js-1, Mm, -1
           pR(j-1) = ((12 - 10*c(j))*pR(j) - c(j+1)*pR(j+1))/c(j-1)
        end do
        sL = maxval(abs(pL(0:Mm+1))); sR = maxval(abs(pR(Mm-1:N)))
        pL = pL/sL; pR = pR/sR
        D = pL(Mm+1)*pR(Mm) - pL(Mm)*pR(Mm+1)
        jg = Mm; if (abs(pR(Mm+1)) > abs(pR(Mm))) jg = Mm + 1
        u(0:jg) = pL(0:jg); u(jg+1:N) = pR(jg+1:N)*pL(jg)/pR(jg)
      end subroutine shoot

      subroutine eigen(l, m, N, ts, lam, u)
        integer,  intent(in)  :: l, m, N
        real(dp), intent(in)  :: ts
        real(dp), intent(out) :: lam, u(0:N)
        real(dp) :: a, bb, fa, fm, mid, D
        integer  :: it
        a = l*(l+1) - l - 0.5_dp; bb = l*(l+1) + l + 1.5_dp
        call shoot(a, m, N, ts, fa, u)
        do it = 1, 64
           mid = 0.5_dp*(a + bb)
           call shoot(mid, m, N, ts, fm, u)
           if (sign(1.0_dp, fm) == sign(1.0_dp, fa)) then
              a = mid; fa = fm
           else
              bb = mid
           end if
        end do
        lam = 0.5_dp*(a + bb)
        call shoot(lam, m, N, ts, D, u)
        u = u/sqrt(simpson(u*u, pi/N, N))
      end subroutine eigen
    end module rotor_mod

    program ch2
      use legendre_mod
      use rotor_mod
      implicit none
      integer, parameter :: NN = 400
      real(dp) :: P(0:200), xq(30), wq(30), G(18,18), Pq(0:20), u(0:NN), ex(0:NN), lam, c2, c2ex, mx, t
      real(dp), allocatable :: uu(:)
      integer  :: i, j, k, l, m, Ns(7) = [20, 40, 80, 160, 320, 640, 1280]
      integer  :: ll(9) = [0,1,2,1,2,3,2,3,5], mm(9) = [0,0,0,1,1,1,2,2,3], lconv(3) = [2, 2, 3]
      real(dp) :: e1(7), e2(7), xA(3) = [0.3_dp, 0.3_dp, 0.9_dp]
      integer  :: lA(3) = [10, 40, 100]

      print '(a)', repeat('=',78)
      print '(a)', 'PART A  Legendre functions (Fortran)'
      print '(a)', repeat('=',78)
      do k = 1, 3
         l = lA(k); t = xA(k)
         call leg_rec(l, t, P(0:l))
         print '(a,i4,a,f4.1,a,es24.15,a,es24.15,a,es9.2)', ' l=', l, ' x=', t, '  Bonnet=', P(l), '  sum=', &
              leg_sum(l, t), '  rel.diff=', abs(leg_sum(l, t)/P(l) - 1)
      end do
      call plm_bar(200, 180, 0.5_dp, P)
      print '(a,es24.15,a)', ' Pbar_200^180(0.5) = ', P(200), '   (mpmath: 7.231608361615227e-02)'
      call gauss_legendre(30, xq, wq)
      G = 0.0_dp
      do k = 1, 30
         call plm_bar(20, 3, xq(k), Pq)
         do i = 3, 20
            do j = 3, 20
               G(i-2,j-2) = G(i-2,j-2) + wq(k)*Pq(i)*Pq(j)
            end do
         end do
      end do
      do i = 1, 18
         G(i,i) = G(i,i) - 1.0_dp
      end do
      print '(a,es9.2)', ' orthonormality Pbar_l^3 (l=3..20), 30-pt Gauss-Legendre: max|G-I| = ', maxval(abs(G))
      print '(a)', ' Gauss-Legendre errors, int_{-1}^{1} e^x dx and int 1/(1+25x^2) dx:'
      do k = 2, 30, 4
         call gauss_legendre(k, xq(1:k), wq(1:k))
         print '(a,i3,2es11.2)', '   n=', k, abs(sum(wq(1:k)*exp(xq(1:k))) - (exp(1.0_dp) - exp(-1.0_dp))), &
              abs(sum(wq(1:k)/(1 + 25*xq(1:k)**2)) - 0.4_dp*atan(5.0_dp))
      end do

      print '(/a)', repeat('=',78)
      print '(a)', 'PART B  Angular equation, Numerov, N = 400, t_s = 0.4'
      print '(a)', repeat('=',78)
      print '(a2,a3,a18,a7,a10,a16,a12,a10,a10)', 'l', 'm', 'lambda', 'l(l+1)', '|dlam|', 'norm', 'max|u-ue|', &
           '<cos^2>', 'exact'
      do k = 1, 9
         l = ll(k); m = mm(k)
         call eigen(l, m, NN, 0.4_dp, lam, u)
         do j = 0, NN
            t = j*pi/NN
            call plm_bar(l, m, cos(t), P(0:l))
            ex(j) = sqrt(abs(sin(t)))*P(l)
         end do
         if (sum(u*ex) < 0) u = -u
         mx = maxval(abs(u - ex))
         c2 = simpson(u*u*cos([(j*pi/NN, j=0,NN)])**2, pi/NN, NN)
         c2ex = (2.0_dp*l*(l+1) - 2*m*m - 1)/((2*l - 1)*(2*l + 3))
         print '(i2,i3,f18.12,i7,es10.1,f16.12,es12.1,2f10.7)', l, m, lam, l*(l+1), abs(lam - l*(l+1)), &
              simpson(u*u, pi/NN, NN), mx, c2, c2ex
      end do

      open(10, file='ch2_f_conv.dat', status='replace')
      print '(/a)', 'Error of lambda vs N: Frobenius start at first nodes | at t_s = 0.4'
      do m = 0, 2
         do i = 1, 7
            allocate(uu(0:Ns(i)))
            call eigen(lconv(m+1), m, Ns(i), 0.0_dp, lam, uu); e1(i) = abs(lam - lconv(m+1)*(lconv(m+1)+1))
            call eigen(lconv(m+1), m, Ns(i), 0.4_dp, lam, uu); e2(i) = abs(lam - lconv(m+1)*(lconv(m+1)+1))
            write(10,'(i3,i6,3es16.7)') m, Ns(i), pi/Ns(i), e1(i), e2(i)
            deallocate(uu)
         end do
         print '(a,i1,a,7es9.1)', ' m=', m, ' first nodes:', e1
         print '(a,i1,a,7es9.1)', ' m=', m, ' t_s = 0.4  :', e2
      end do
      close(10)
    end program ch2

## 2.7 Results, normalisation and verification

**Part A.**

| **l** | **x** | **Bonnet recurrence** | **rel. error recurrence** | **rel. error explicit sum** |
|---:|---:|---:|---:|---:|
| 10 | 0.30 | 0.2514763495160157 | 2.2e-16 | 4.4e-16 |
| 40 | 0.30 | 0.1251158458557079 | 2.2e-16 | 3.0e-12 |
| 60 | 0.05 | −0.1019617243819477 | 0 | 8.2e-16 |
| 100 | 0.90 | 0.1022658205587189 | 4.1e-16 | 6.7e+17 |

For $`l = 100`$, $`x = 0.9`$ the explicit sum returns a number of order $`10^{17}`$ instead of $`0.10`$. The normalised recurrence gives $`{\bar{P}}_{200}^{180}(0.5) = 0.07231608361615147`$ (relative error $`1.1 \times 10^{- 14}`$) where the unnormalised one overflows. Orthonormality of $`{\bar{P}}_{3}^{3}\ldots{\bar{P}}_{20}^{3}`$ with a 30-point rule: $`7 \times 10^{- 16}`$; agreement with SciPy `lpmv`: $`4 \times 10^{- 15}`$.

**Part B** ($`N = 400`$, $`\theta_{s} = 0.4`$). A scan of $`D(\lambda)`$ for $`m = 1`$ finds sign changes near 2.02, 5.97, 11.98, 19.98, 29.98, 41.98 — exactly $`l(l + 1)`$ for $`l = 1\ldots 6`$ and no spurious root.

| **l** | **m** | **λ Numerov** | **l(l+1)** | **\|Δλ\|** | **∫u²dθ** | **max\|u − u_ex\|** | **⟨cos²θ⟩** | **exact** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | −0.000000002115 | 0 | 2.1e-09 | 1.000000000000 | 7.8e-09 | 0.3333333 | 0.3333333 |
| 1 | 0 | 1.999999994594 | 2 | 5.4e-09 | 1.000000000000 | 1.4e-08 | 0.6000000 | 0.6000000 |
| 2 | 0 | 5.999999991221 | 6 | 8.8e-09 | 1.000000000000 | 1.7e-08 | 0.5238095 | 0.5238095 |
| 1 | 1 | 2.000000000168 | 2 | 1.7e-10 | 1.000000000000 | 1.2e-10 | 0.2000000 | 0.2000000 |
| 2 | 1 | 5.999999998116 | 6 | 1.9e-09 | 1.000000000000 | 4.5e-10 | 0.4285714 | 0.4285714 |
| 3 | 1 | 11.999999979338 | 12 | 2.1e-08 | 1.000000000000 | 1.2e-09 | 0.4666667 | 0.4666667 |
| 2 | 2 | 5.999999999185 | 6 | 8.1e-10 | 1.000000000000 | 5.6e-11 | 0.1428571 | 0.1428571 |
| 3 | 2 | 11.999999989533 | 12 | 1.0e-08 | 1.000000000000 | 4.0e-10 | 0.3333333 | 0.3333333 |
| 5 | 3 | 29.999999892684 | 30 | 1.1e-07 | 1.000000000000 | 4.7e-09 | 0.3504273 | 0.3504274 |

Orthogonality for $`m = 1`$: $`7 \times 10^{- 10}`$; parity $`( - 1)^{l + m}`$ satisfied to $`8 \times 10^{- 12}`$.

<figure>
<img src="docs/special-functions/media/media/image13.png" style="width:5.83333in;height:2.45in" alt="(a) Numerov solutions u(\theta) and the exact \sqrt{\sin\theta}\,\bar P_l^m(\cos\theta). (b) Polar diagrams of |\bar P_l^m(\cos\theta)|^2 (the familiar orbital shapes)." />
<figcaption><p>(a) Numerov solutions <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>u</mi><mo stretchy="false" form="prefix">(</mo><mi>θ</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">u(\theta)</annotation></semantics></math> and the exact <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msqrt><mrow><mi>s</mi><mi>i</mi><mi>n</mi><mi>θ</mi></mrow></msqrt><mspace width="0.167em"></mspace><msubsup><mover><mi>P</mi><mo accent="true">‾</mo></mover><mi>l</mi><mi>m</mi></msubsup><mo stretchy="false" form="prefix">(</mo><mi>c</mi><mi>o</mi><mi>s</mi><mi>θ</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">\sqrt{sin\theta}\,{\bar{P}}_{l}^{m}(cos\theta)</annotation></semantics></math>. (b) Polar diagrams of <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msup><mrow><mo stretchy="true" form="prefix">|</mo><msubsup><mover><mi>P</mi><mo accent="true">‾</mo></mover><mi>l</mi><mi>m</mi></msubsup><mo stretchy="false" form="prefix">(</mo><mi>c</mi><mi>o</mi><mi>s</mi><mi>θ</mi><mo stretchy="false" form="postfix">)</mo><mo stretchy="true" form="postfix">|</mo></mrow><mn>2</mn></msup><annotation encoding="application/x-tex">\left| {\bar{P}}_{l}^{m}(cos\theta) \right|^{2}</annotation></semantics></math> (the familiar orbital shapes).</p></figcaption>
</figure>

## 2.8 Error analysis and convergence

<figure>
<img src="docs/special-functions/media/media/image14.png" style="width:5.83333in;height:2.21667in" alt="(a) P_{40}(x): the explicit sum loses accuracy away from x=0, the Bonnet recurrence does not. (b) Gauss–Legendre converges exponentially for e^x (machine precision with 8 nodes) and for the Runge function 1/(1+25x^2) (more slowly, because of the poles at \pm i/5), algebraically for |x|^3; the trapezoid rule converges only as n^{-2}." />
<figcaption><p>(a) <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msub><mi>P</mi><mn>40</mn></msub><mo stretchy="false" form="prefix">(</mo><mi>x</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">P_{40}(x)</annotation></semantics></math>: the explicit sum loses accuracy away from <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>x</mi><mo>=</mo><mn>0</mn></mrow><annotation encoding="application/x-tex">x = 0</annotation></semantics></math>, the Bonnet recurrence does not. (b) Gauss–Legendre converges exponentially for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msup><mi>e</mi><mi>x</mi></msup><annotation encoding="application/x-tex">e^{x}</annotation></semantics></math> (machine precision with 8 nodes) and for the Runge function <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mn>1</mn><mi>/</mi><mrow><mo stretchy="true" form="prefix">(</mo><mn>1</mn><mo>+</mo><mn>25</mn><msup><mi>x</mi><mn>2</mn></msup><mo stretchy="true" form="postfix">)</mo></mrow></mrow><annotation encoding="application/x-tex">1/\left( 1 + 25x^{2} \right)</annotation></semantics></math> (more slowly, because of the poles at <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>±</mi><mi>i</mi><mi>/</mi><mn>5</mn></mrow><annotation encoding="application/x-tex">\pm i/5</annotation></semantics></math>), algebraically for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mo stretchy="false" form="prefix">|</mo><mi>x</mi><msup><mo stretchy="false" form="prefix">|</mo><mn>3</mn></msup></mrow><annotation encoding="application/x-tex">|x|^{3}</annotation></semantics></math>; the trapezoid rule converges only as <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msup><mi>n</mi><mrow><mi>−</mi><mn>2</mn></mrow></msup><annotation encoding="application/x-tex">n^{- 2}</annotation></semantics></math>.</p></figcaption>
</figure>

| **N** | **h** | **m=0 first nodes** | **m=0 θ_s=0.4** | **m=1 first nodes** | **m=1 θ_s=0.4** | **m=2 first nodes** | **m=2 θ_s=0.4** |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 0.157 | 1.44e-02 | 5.01e-04 | 2.84e-04 | 3.74e-04 | 1.65e-03 | 1.78e-03 |
| 40 | 0.0785 | 1.63e-02 | 6.88e-05 | 1.90e-04 | 2.03e-05 | 1.06e-04 | 1.06e-04 |
| 80 | 0.0393 | 1.70e-02 | 5.10e-06 | 5.60e-05 | 1.21e-06 | 6.93e-06 | 6.56e-06 |
| 160 | 0.0196 | 1.72e-02 | 3.49e-07 | 1.46e-05 | 7.30e-08 | 4.53e-07 | 4.09e-07 |
| 320 | 0.00982 | 1.73e-02 | 2.08e-08 | 3.69e-06 | 4.64e-09 | 2.95e-08 | 2.56e-08 |
| 640 | 0.00491 | 1.73e-02 | 1.40e-09 | 9.26e-07 | 2.83e-10 | 1.92e-09 | 1.59e-09 |
| 1280 | 0.00245 | 1.74e-02 | 9.75e-11 | 2.32e-07 | 2.00e-11 | 1.26e-10 | 1.04e-10 |
| **order** |  | **0.0** | **3.9** | **1.9** | **4.0** | **3.9** | **4.0** |

<figure>
<img src="docs/special-functions/media/media/image15.png" style="width:4.2in;height:2.67273in" alt="The start fault in the angular equation: with the start at the first grid nodes the order is \min(4,2m) — no convergence at all for m=0; the Frobenius start at fixed \theta_s gives order 4 for every m." />
<figcaption><p>The start fault in the angular equation: with the start at the first grid nodes the order is <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mrow><mi mathvariant="normal">min</mi><mo>&#8289;</mo></mrow><mo stretchy="false" form="prefix">(</mo><mn>4</mn><mo>,</mo><mn>2</mn><mi>m</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">\min(4,2m)</annotation></semantics></math> — no convergence at all for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>m</mi><mo>=</mo><mn>0</mn></mrow><annotation encoding="application/x-tex">m = 0</annotation></semantics></math>; the Frobenius start at fixed <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>θ</mi><mi>s</mi></msub><annotation encoding="application/x-tex">\theta_{s}</annotation></semantics></math> gives order 4 for every <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mi>m</mi><annotation encoding="application/x-tex">m</annotation></semantics></math>.</p></figcaption>
</figure>

This table is the clearest illustration of the start fault of Part 0: for $`m = 0`$ the error is $`1.7 \times 10^{- 2}`$ *whatever the step* — a calculation that looks perfectly converged in $`h`$ and is wrong in the second digit. Only a comparison with the exact result or a change of start strategy reveals it.

## 2.9 Exercises

1.  **Gauss–Legendre exactness.** Show that the $`n`$-point rule is exact for degree $`2n - 1`$; verify that the 30-point rule integrates $`x^{58}`$ exactly. *Answer:* error $`3.5 \times 10^{- 17}`$.
2.  **Addition theorem.** Verify numerically $`\sum_{m = - l}^{l}\left| Y_{lm}(\theta,\phi) \right|^{2} = (2l + 1)/4\pi`$ for $`l = 5`$, $`\theta = 0.7`$ using `plm_bar`. *Answer:* $`0.8753521870054248`$ vs $`0.8753521870054244`$.
3.  **Why does the Runge function converge slowly?** Relate the convergence rate of Gauss–Legendre for $`1/\left( 1 + 25x^{2} \right)`$ to the Bernstein ellipse through the poles $`\pm i/5`$, and estimate the rate $`\rho^{- 2n}`$ with $`\rho = 0.2 + \sqrt{1.04} = 1.2198`$. *Answer:* $`\rho^{- 80} = 1.3 \times 10^{- 7}`$, in agreement with the computed error $`1.3 \times 10^{- 7}`$ at $`n = 40`$.
4.  **Rotor in an electric field (Stark effect / hindered rotor).** Add $`\beta\cos\theta`$ to the angular Hamiltonian ($`m = 0`$): $`u'' + \left\lbrack \lambda + \frac{1}{4} + \frac{1}{4\sin^{2}\theta} - \beta\cos\theta \right\rbrack u = 0`$. (a) Show that second-order perturbation theory gives $`\lambda_{0} \approx - \beta^{2}/6`$. (b) Compute $`\lambda_{0}`$ for $`\beta = 0.1`$ and $`1`$. (c) **Trap:** the Frobenius series must now include the expansion of $`\cos\theta`$ about each pole (different signs at the two poles); a series that ignores it gives a wrong answer that converges perfectly in $`h`$. *Answer:* $`\lambda_{0} = - 0.0016656495`$ ($`\beta = 0.1`$; perturbation theory $`- 0.0016667`$), $`\lambda_{0} = - 0.157663483`$ ($`\beta = 1`$), confirmed by diagonalising the Hamiltonian in the basis $`{\bar{P}}_{l}^{0}`$, $`l < 40`$, where $`\langle l\left| \cos\theta \right|l + 1\rangle = (l + 1)/\sqrt{(2l + 1)(2l + 3)}`$.
5.  **The** $`m = 0`$ **fault, theory.** Show that for $`m = 0`$ the irregular solution behaves as $`\theta^{1/2}\ln\theta`$ and explain why the eigenvalue error does not tend to zero: the ratio of regular to irregular solution at $`\theta \approx h`$ is $`1/\left| \ln h \right|`$ instead of a positive power of $`h`$, and the contamination amplitude also involves the $`h`$-independent defect $`\delta`$. The table shows that the error in fact settles at a constant, $`\approx 1.7 \times 10^{- 2}`$.
