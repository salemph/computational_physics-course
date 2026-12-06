# Chapter 1 — Laguerre polynomials and the hydrogen atom

## 1.1 The function

The **generalised (associated) Laguerre polynomials** $`L_{n}^{(\alpha)}(x)`$, $`\alpha > - 1`$, are the polynomial solutions of

$$
x\, y'' + (\alpha + 1 - x)\, y' + n\, y = 0\quad\quad\text{(DLMF §18.8)}.
$$python

Main properties (DLMF §18.3, §18.5, §18.9; Szegő 1939, ch. 5; Arfken et al. 2013, §18.3):

- Rodrigues formula: $`L_{n}^{(\alpha)}(x) = \frac{x^{- \alpha}e^{x}}{n!}\frac{d^{n}}{dx^{n}}\left( e^{- x}x^{n + \alpha} \right)`$.
- Explicit sum: $`L_{n}^{(\alpha)}(x) = \sum_{k = 0}^{n}( - 1)^{k}\binom{n + \alpha}{n - k}\frac{x^{k}}{k!}`$.
- Orthogonality on $`\lbrack 0,\infty)`$: $`\int_{0}^{\infty}x^{\alpha}e^{- x}L_{m}^{(\alpha)}L_{n}^{(\alpha)}\, dx = \frac{\Gamma(n + \alpha + 1)}{n!}\,\delta_{mn}`$.
- Three-term recurrence: $`(n + 1)L_{n + 1}^{(\alpha)} = (2n + 1 + \alpha - x)L_{n}^{(\alpha)} - (n + \alpha)L_{n - 1}^{(\alpha)}`$, $`L_{0} = 1`$, $`L_{1} = 1 + \alpha - x`$.
- Derivative: $`x\,\frac{d}{dx}L_{n}^{(\alpha)} = nL_{n}^{(\alpha)} - (n + \alpha)L_{n - 1}^{(\alpha)}`$.
- Generating function: $`\sum_{n}^{}L_{n}^{(\alpha)}(x)t^{n} = (1 - t)^{- \alpha - 1}e^{- xt/(1 - t)}`$.
- Zeros: $`n`$ real simple zeros in $`(0,4n + 2\alpha + 2)`$; they are the nodes of Gauss–Laguerre quadrature.

<figure>
<img src="docs/special-functions/media/media/image6.png" style="width:5.83333in;height:2.21667in" alt="Laguerre polynomials and the orthonormal Laguerre functions e^{-x/2}L_n(x)." />
<figcaption><p>Laguerre polynomials and the orthonormal Laguerre functions <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msup><mi>e</mi><mrow><mi>−</mi><mi>x</mi><mi>/</mi><mn>2</mn></mrow></msup><msub><mi>L</mi><mi>n</mi></msub><mo stretchy="false" form="prefix">(</mo><mi>x</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">e^{- x/2}L_{n}(x)</annotation></semantics></math>.</p></figcaption>
</figure>

## 1.2 The physics: hydrogen atom

For $`V = - Z/r`$ the separation $`\psi = R_{nl}(r)Y_{lm}(\theta,\phi)`$, $`u = rR`$, gives

$$
u'' = \left\lbrack \frac{l(l + 1)}{r^{2}} - \frac{2Z}{r} - 2E \right\rbrack u,\quad\quad u(0) = 0,\ u(\infty) = 0.
$$python

Writing $`u = \rho^{l + 1}e^{- \rho/2}f(\rho)`$, $`\rho = 2Zr/n`$, turns this into the Laguerre equation with $`\alpha = 2l + 1`$; normalisability forces $`f`$ to be a polynomial, which quantises the energy (Bethe & Salpeter 1957, §1–3; Landau & Lifshitz 1977, §36; Griffiths & Schroeter 2018, §4.2; DLMF §18.39):

$$
E_{n} = - \frac{Z^{2}}{2n^{2}},\quad\quad R_{nl}(r) = \sqrt{\left( \frac{2Z}{n} \right)^{3}\frac{(n - l - 1)!}{2n\,(n + l)!}}\mspace{6mu} e^{- \rho/2}\rho^{l}\, L_{n - l - 1}^{(2l + 1)}(\rho),\quad n = l + 1,l + 2,\ldots
$$python

Exact expectation values used for verification: $`\langle r\rangle = \frac{1}{2Z}\left\lbrack 3n^{2} - l(l + 1) \right\rbrack`$, $`\langle r^{2}\rangle = \frac{n^{2}}{2Z^{2}}\left\lbrack 5n^{2} + 1 - 3l(l + 1) \right\rbrack`$, $`\langle 1/r\rangle = Z/n^{2}`$, virial theorem $`\langle V\rangle = 2E`$.

## 1.3 Analytical scheme

**Part A — computing** $`L_{n}^{(\alpha)}`$**.**

1.  *Recurrence* (stable: $`L_{n}`$ is a dominant solution) from $`L_{0},L_{1}`$.
2.  *Explicit sum* — for comparison only: its terms alternate in sign and grow like $`x^{k}/k!`$, so for large $`x`$ the sum suffers catastrophic cancellation.
3.  *Gauss–Laguerre nodes*: Newton iteration $`z \leftarrow z - L_{n}/L_{n}'`$ with the Stroud–Secrest initial guesses (as in Numerical Recipes, Press et al. 2007, §4.6); weights $`w_{i} = \frac{\Gamma(n + \alpha + 1)\, x_{i}}{n!\,(n + 1)^{2}\,\left\lbrack L_{n + 1}^{(\alpha)}\left( x_{i} \right) \right\rbrack^{2}}`$. Check: Golub–Welsch eigenvalues of the Jacobi matrix with diagonal $`2k + 1 + \alpha`$ and off-diagonal $`- \sqrt{k(k + \alpha)}`$.

**Part B — Numerov for hydrogen.**

- Grid $`r_{j} = jh`$, $`j = 0..N`$, box $`R = 40n`$ (the tail is $`\propto r^{n}e^{- r/n}`$).
- $`k_{j}^{2} = 2E + 2/r_{j} - l(l + 1)/r_{j}^{2}`$, $`c_{j} = 1 + h^{2}k_{j}^{2}/12`$.
- **Frobenius start**: $`u = r^{l + 1}\sum_{k}^{}a_{k}r^{k}`$ with $`a_{0} = 1`$, $`a_{1} = - 2/(2l + 2)`$,

$$
k(k + 2l + 1)\, a_{k} = - 2a_{k - 1} - 2E\, a_{k - 2},
$$

- evaluated on all nodes $`r_{j} \leq r_{s} + h`$, $`r_{s} = 0.25`$. For comparison: the **naive start** $`u_{0} = 0`$, $`u_{1} = h^{l + 1}`$.

<!-- -->

- **Two-sided shooting** (as for the oscillator of the first course): outward Numerov up to the node $`m`$ nearest the *outer* classical turning point $`r_{t} = \left\lbrack 1 + \sqrt{1 + 2El(l + 1)} \right\rbrack/( - 2E)`$; inward Numerov from $`R`$ with $`u_{N} = 0`$, $`u_{N - 1} = 10^{- 30}`$.
- Matching function: discrete Wronskian $`D(E) = u_{m + 1}^{L}u_{m}^{R} - u_{m}^{L}u_{m + 1}^{R}`$; scan $`E`$ on a logarithmic grid, refine by bisection (60 halvings).
- Normalise with Simpson; compare with $`rR_{nl}`$ built from the **Part A recurrence** (so Part A is verified by Part B and vice versa).

## 1.4 Logic chart

<figure>
<img src="docs/special-functions/media/media/image7.png" style="width:3.38333in;height:5.49173in" alt="Logic chart of the hydrogen program (Part B). Part A follows the generic charts of Part 0." />
<figcaption aria-hidden="true"><p>Logic chart of the hydrogen program (Part B). Part A follows the generic charts of Part 0.</p></figcaption>
</figure>

## 1.5 Python 3 code

File: `ch1_laguerre_hydrogen.py`

    #!/usr/bin/env python3
    """
    Chapter 1 -- LAGUERRE POLYNOMIALS and the HYDROGEN ATOM (Numerov)
    =================================================================
    Part A : computation of the generalised Laguerre polynomials L_n^(a)(x)
             * three-term recurrence  (stable)               DLMF §18.9
             * explicit finite sum    (cancellation!)          DLMF §18.5
             * Gauss-Laguerre nodes/weights: Newton on L_n^(a), and Golub-Welsch
             * verification: orthogonality by quadrature, mpmath reference
             * error analysis: sum vs recurrence, quadrature convergence
    Part B : hydrogen atom, radial equation (hbar = m_e = e = 4 pi eps0 = 1, Z = 1)
             u'' = [ l(l+1)/r^2 - 2/r - 2E ] u ,  u = r R(r)
             exact  E_n = -1/(2n^2),  R_nl ~ e^{-r/n} (2r/n)^l L_{n-l-1}^{(2l+1)}(2r/n)
             Numerov, two-sided shooting, Frobenius start at r_s, Wronskian matching
             * verification: normalisation, comparison with the Laguerre-based
               exact R_nl (computed with Part A), <r>, virial <V> = 2E, orthogonality
             * error analysis: start at first grid nodes vs fixed r_s, h^4 law
    Outputs: tables + ch1_functions.png, ch1_partA_errors.png, ch1_hydrogen.png,
             ch1_convergence.png
    """
    import numpy as np
    from math import lgamma, exp, factorial
    import mpmath as mp
    from scipy.linalg import eigh_tridiagonal
    from scipy.special import eval_genlaguerre
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#7a5cd6"]
    mp.mp.dps = 50


    def style(ax):
        ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25, which="both")


    # ============================================================ PART A
    def laguerre_rec(n, a, x):
        """L_0..L_n^(a)(x) by the three-term recurrence (returns array shape (n+1, len(x)))
           (k+1) L_{k+1} = (2k+1+a-x) L_k - (k+a) L_{k-1}"""
        x = np.asarray(x, float)
        L = np.zeros((n + 1,) + x.shape)
        L[0] = 1.0
        if n >= 1:
            L[1] = 1.0 + a - x
        for k in range(1, n):
            L[k + 1] = ((2 * k + 1 + a - x) * L[k] - (k + a) * L[k - 1]) / (k + 1)
        return L


    def laguerre_sum(n, a, x):
        """explicit sum  L_n^(a)(x) = sum_k (-1)^k C(n+a, n-k) x^k / k!"""
        x = np.asarray(x, float)
        s = np.zeros_like(x)
        for k in range(n + 1):
            binom = exp(lgamma(n + a + 1) - lgamma(n - k + 1) - lgamma(a + k + 1))
            s += (-1) ** k * binom * x ** k / factorial(k)
        return s


    def gauss_laguerre_newton(n, a=0.0, tol=1e-15):
        """nodes & weights of n-point Gauss-Laguerre rule: Newton on L_n^(a)
           with the Stroud-Secrest / Numerical Recipes initial guesses."""
        x = np.zeros(n); w = np.zeros(n)
        for i in range(n):
            if i == 0:
                z = (1 + a) * (3 + 0.92 * a) / (1 + 2.4 * n + 1.8 * a)
            elif i == 1:
                z = x[0] + (15 + 6.25 * a) / (1 + 0.9 * a + 2.5 * n)
            else:
                ai = i - 1
                z = x[i - 1] + ((1 + 2.55 * ai) / (1.9 * ai) + 1.26 * ai * a / (1 + 3.5 * ai)) \
                    * (x[i - 1] - x[i - 2]) / (1 + 0.3 * a)
            for _ in range(100):
                L = laguerre_rec(n, a, np.array([z]))[:, 0]
                dL = (n * L[n] - (n + a) * L[n - 1]) / z       # derivative, DLMF §18.9
                dz = L[n] / dL
                z -= dz
                if abs(dz) < tol * max(1.0, z):
                    break
            x[i] = z
            Lp1 = laguerre_rec(n + 1, a, np.array([z]))[n + 1, 0]
            w[i] = exp(lgamma(n + a + 1) - lgamma(n + 1)) * z / ((n + 1) ** 2 * Lp1 ** 2)
        return x, w


    def gauss_laguerre_gw(n, a=0.0):
        """Golub-Welsch: eigenvalues of the symmetric Jacobi matrix"""
        k = np.arange(n)
        d = 2 * k + 1 + a
        e = -np.sqrt((k[1:]) * (k[1:] + a))
        x, V = eigh_tridiagonal(d, e)
        w = exp(lgamma(a + 1)) * V[0] ** 2
        return x, w


    def partA():
        print("=" * 78)
        print("PART A  Generalised Laguerre polynomials L_n^(a)(x)")
        print("=" * 78)
        # --- 1. values vs high-precision reference
        xs = np.array([0.5, 5.0, 20.0, 60.0])
        print("Recurrence vs explicit sum vs mpmath (50 digits), n = 30, a = 1")
        print(f"{'x':>6} {'recurrence':>24} {'mpmath':>24} {'rel.err rec':>12} {'rel.err sum':>12}")
        for x in xs:
            ref = float(mp.laguerre(30, 1, x))
            r = laguerre_rec(30, 1, np.array([x]))[30, 0]
            s = laguerre_sum(30, 1, np.array([x]))[0]
            print(f"{x:6.1f} {r:24.15e} {ref:24.15e} {abs(r-ref)/abs(ref):12.2e} {abs(s-ref)/abs(ref):12.2e}")
        # --- 2. Gauss-Laguerre rules
        xn, wn = gauss_laguerre_newton(20)
        xg, wg = gauss_laguerre_gw(20)
        print(f"\n20-point Gauss-Laguerre: max|x_newton - x_GW| = {np.max(abs(xn-xg)):.2e}, "
              f"max|w_newton - w_GW|/w = {np.max(abs(wn-wg)/wg):.2e}, sum w = {wn.sum():.15f}")
        # --- 3. orthogonality by quadrature  int e^-x x^a L_m L_n = Gamma(n+a+1)/n! delta
        a = 2.0
        xq, wq = gauss_laguerre_newton(40, a)
        L = laguerre_rec(12, a, xq)
        G = (L * wq) @ L.T
        hn = np.array([exp(lgamma(n + a + 1) - lgamma(n + 1)) for n in range(13)])
        print(f"orthogonality (a=2, n,m<=12, 40-pt rule): max |G_mn/h_n - delta| = "
              f"{np.max(abs(G/np.sqrt(np.outer(hn,hn)) - np.eye(13))):.2e}")
        print(f"agreement with scipy eval_genlaguerre (n<=12, 40 nodes): "
              f"{np.max(abs(L - np.array([eval_genlaguerre(n, a, xq) for n in range(13)]))/(1+abs(L))):.2e}")

        # --- error analysis figure data
        xx = np.linspace(0.1, 100, 300)
        ref = np.array([float(mp.laguerre(30, 1, x)) for x in xx])
        e_rec = abs(laguerre_rec(30, 1, xx)[30] - ref) / abs(ref)
        e_sum = abs(laguerre_sum(30, 1, xx) - ref) / abs(ref)
        # quadrature convergence
        ns = np.arange(2, 41, 2)
        f1 = lambda x: np.cos(x)                    # int e^-x cos x = 1/2
        f2 = lambda x: 1 / (1 + x)                  # int e^-x/(1+x) = e E1(1)
        f3 = lambda x: np.sqrt(x)                   # int e^-x sqrt x = sqrt(pi)/2
        ex2 = float(mp.e * mp.e1(1))
        err = {k: [] for k in ("cos", "1/(1+x)", "sqrt")}
        for n in ns:
            xq, wq = gauss_laguerre_newton(n)
            err["cos"].append(abs(wq @ f1(xq) - 0.5))
            err["1/(1+x)"].append(abs(wq @ f2(xq) - ex2))
            err["sqrt"].append(abs(wq @ f3(xq) - np.sqrt(np.pi) / 2))
        print("\nGauss-Laguerre quadrature errors:")
        for i, n in enumerate(ns):
            if n in (2, 6, 10, 20, 30, 40):
                print(f"  n={n:2d}: cos {err['cos'][i]:.2e}   1/(1+x) {err['1/(1+x)'][i]:.2e}   sqrt(x) {err['sqrt'][i]:.2e}")
        sl = np.polyfit(np.log(ns[5:]), np.log(err["sqrt"][5:]), 1)[0]
        print(f"  sqrt(x): algebraic decay ~ n^{sl:.2f}")

        # ---- figures
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        x = np.linspace(0, 15, 600)
        L = laguerre_rec(5, 0, x)
        for n in range(6):
            ax[0].plot(x, L[n], color=C[n], lw=2, label=f"$L_{n}$")
        ax[0].set(ylim=(-10, 20), xlabel="x", title=r"(a) Laguerre polynomials $L_n(x)$ ($\alpha=0$)")
        ax[0].legend(frameon=False, fontsize=8, ncol=3)
        for n in range(4):
            y = np.exp(-x / 2) * laguerre_rec(n, 0, x)[n]
            ax[1].plot(x, y, color=C[n], lw=2, label=f"$e^{{-x/2}}L_{n}$")
        ax[1].set(xlabel="x", title="(b) Laguerre functions (orthonormal on $[0,\\infty)$)")
        ax[1].legend(frameon=False, fontsize=8)
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch1_functions.png", dpi=170)

        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        ax[0].semilogy(xx, e_sum + 1e-17, color=C[1], lw=1.5, label="explicit sum")
        ax[0].semilogy(xx, e_rec + 1e-17, color=C[0], lw=1.5, label="three-term recurrence")
        ax[0].set(xlabel="x", ylabel="relative error", title=r"(a) $L_{30}^{(1)}(x)$ vs 50-digit reference")
        ax[0].legend(frameon=False, fontsize=8)
        for i, (k, mk) in enumerate(zip(err, ("o-", "s-", "^-"))):
            ax[1].semilogy(ns, np.array(err[k]) + 1e-18, mk, color=C[i], lw=2, ms=4, label=fr"$\int_0^\infty e^{{-x}}\,{k}\,dx$" if k != "sqrt" else r"$\int_0^\infty e^{-x}\sqrt{x}\,dx$")
        ax[1].set(xlabel="number of nodes n", ylabel="absolute error", title="(b) Gauss–Laguerre quadrature convergence")
        ax[1].legend(frameon=False, fontsize=8)
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch1_partA_errors.png", dpi=170)


    # ============================================================ PART B
    def R_exact(n, l, r):
        """normalised hydrogen radial function from the Laguerre recurrence (Part A)"""
        rho = 2 * r / n
        norm = np.sqrt((2.0 / n) ** 3 * exp(lgamma(n - l) - lgamma(n + l + 1)) / (2 * n))
        return norm * np.exp(-rho / 2) * rho ** l * laguerre_rec(n - l - 1, 2 * l + 1, rho)[n - l - 1]


    def frobenius(r, l, E, nterm=40):
        """u(r) = r^{l+1} sum a_k r^k,  a_k k(k+2l+1) = -2 a_{k-1} - 2E a_{k-2}"""
        a = [1.0, -2.0 / (2 * l + 2)]
        for k in range(2, nterm):
            a.append((-2 * a[k - 1] - 2 * E * a[k - 2]) / (k * (k + 2 * l + 1)))
        s = np.zeros_like(r); p = np.ones_like(r)
        for ak in a:
            s += ak * p; p = p * r
        return r ** (l + 1) * s


    def simpson(y, h):
        return h / 3 * (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum())


    def shoot(E, l, h, R, rs):
        """returns D(E), assembled u, matching index.  rs = start radius (0 -> first nodes)"""
        N = int(round(R / h)); r = h * np.arange(N + 1)
        k2 = np.zeros(N + 1)
        k2[1:] = 2 * E + 2 / r[1:] - l * (l + 1) / r[1:] ** 2
        c = 1 + h * h * k2 / 12
        naive = rs < 0                                          # textbook start u0=0, u1=h^{l+1}
        js = 0 if naive else max(1, int(rs / h + 0.5))
        # outer classical turning point  E = -1/r + l(l+1)/(2r^2)
        rt = (1 + np.sqrt(max(1 + 2 * E * l * (l + 1), 0))) / (-2 * E)
        m = int(min(max(round(rt / h), js + 3), N - 3))
        pL = np.zeros(N + 1)
        if naive:
            pL[1] = h ** (l + 1)                                # c_0 u_0 taken as 0 (wrong for l<=1)
        else:
            pL[:js + 2] = frobenius(r[:js + 2], l, E)          # series up to the start nodes
        for n in range(js + 1, m + 1):
            pL[n + 1] = ((12 - 10 * c[n]) * pL[n] - c[n - 1] * pL[n - 1]) / c[n + 1]
        pR = np.zeros(N + 1); pR[N - 1] = 1e-30
        for n in range(N - 1, m - 1, -1):
            pR[n - 1] = ((12 - 10 * c[n]) * pR[n] - c[n + 1] * pR[n + 1]) / c[n - 1]
        sL = np.max(abs(pL[:m + 2])); sR = np.max(abs(pR[m - 1:]))
        pL /= sL; pR /= sR
        D = pL[m + 1] * pR[m] - pL[m] * pR[m + 1]
        u = np.concatenate([pL[:m + 1], pR[m + 1:] * pL[m] / pR[m]])
        return D, u, r


    def eigen(n, l, h, R=None, rs=0.25):
        """bisection on D(E) in a bracket of +-15% around a scan-located root"""
        Ex = -0.5 / n ** 2
        R = 40.0 * n if R is None else R                        # box grows with n (u ~ r^n e^{-r/n})
        a, b = Ex * 1.25, Ex * 0.75
        fa = shoot(a, l, h, R, rs)[0]; fb = shoot(b, l, h, R, rs)[0]
        assert np.sign(fa) != np.sign(fb), (n, l, h)
        for _ in range(60):
            mid = 0.5 * (a + b); fm = shoot(mid, l, h, R, rs)[0]
            if np.sign(fm) == np.sign(fa): a, fa = mid, fm
            else: b = mid
        E = 0.5 * (a + b)
        _, u, r = shoot(E, l, h, R, rs)
        u /= np.sqrt(simpson(u * u, h))
        ex = r * R_exact(n, l, r)
        if np.dot(u, ex) < 0: u = -u
        return E, u, r


    def scan_levels(l, h=0.01, R=160.0, rs=0.25):
        """locate all levels of given l with E < -0.02 by scanning D(E) on a log grid"""
        Eg = -np.exp(np.linspace(np.log(0.6), np.log(0.02), 500))
        D = np.array([shoot(E, l, h, R, rs)[0] for E in Eg])
        return [0.5 * (Eg[i] + Eg[i + 1]) for i in np.where(np.sign(D[:-1]) != np.sign(D[1:]))[0]]


    def partB():
        print("\n" + "=" * 78)
        print("PART B  Hydrogen atom: radial Schroedinger equation, Numerov, h = 0.01, R = 40 n")
        print("=" * 78)
        for l in (0, 1, 2):
            lev = scan_levels(l)
            print(f"  scan l={l}: sign changes near E = " + ", ".join(f"{E:.4f}" for E in lev))
        print(f"\n{'n':>2} {'l':>2} {'E Numerov':>17} {'E exact':>13} {'|dE|':>9} {'norm':>15} {'max|u-u_ex|':>12}"
              f" {'<r>':>9} {'<r>exact':>9} {'<V>/2E':>10}")
        states = {}
        for (n, l) in ((1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2), (4, 3)):
            E, u, r = eigen(n, l, 0.01)
            h = r[1]
            ex = r * R_exact(n, l, r)
            rexp = simpson(u * u * r, h)
            Vexp = -simpson(np.concatenate([[0.0], u[1:] ** 2 / r[1:]]), h)        # <V> = -<1/r>
            states[n, l] = (u, r)
            print(f"{n:2d} {l:2d} {E:17.12f} {-0.5/n**2:13.10f} {abs(E+0.5/n**2):9.1e} {simpson(u*u,h):15.12f} "
                  f"{np.max(abs(u-ex)):12.1e} {rexp:9.5f} {(3*n*n-l*(l+1))/2:9.5f} {Vexp/(2*E):10.7f}")
        for l in (0, 1):
            ns = [n for (n, ll) in states if ll == l]
            def ov(a, b):
                ua, ub = states[a, l][0], states[b, l][0]; k = min(len(ua), len(ub))
                return simpson(ua[:k - (k + 1) % 2] * ub[:k - (k + 1) % 2], 0.01)
            O = max(abs(ov(a, b)) for a in ns for b in ns if a < b)
            print(f"  orthogonality l={l}: max |<u_n|u_n'>| (n != n') = {O:.1e}")

        # ---------------- convergence: start strategies
        hs = np.array([0.08, 0.04, 0.02, 0.01, 0.005])
        cases = [(1, 0), (2, 1), (3, 2)]
        err = {}
        for (n, l) in cases:
            for rs, lab in ((-1.0, "naive"), (0.25, "Frobenius")):
                err[n, l, lab] = [abs(eigen(n, l, h, rs=rs)[0] + 0.5 / n ** 2) for h in hs]
        print("\nEigenvalue error vs h  (naive start u0=0,u1=h^(l+1)  |  Frobenius start)")
        print(f"{'h':>8}" + "".join(f"  {'(%d,%d) naive' % c:>14} {'(%d,%d) Frob.' % c:>13}" for c in cases))
        for i, h in enumerate(hs):
            print(f"{h:8.4f}" + "".join(f"  {err[c[0],c[1],'naive'][i]:14.2e} {err[c[0],c[1],'Frobenius'][i]:13.2e}" for c in cases))
        for c in cases:
            for lab in ("naive", "Frobenius"):
                e = np.array(err[c[0], c[1], lab]); ok = e > 2e-12
                p = np.polyfit(np.log(hs[ok][:5]), np.log(e[ok][:5]), 1)[0]
                print(f"  (n,l)={c}: {lab:12s} observed order {p:.2f}")
        # Richardson
        E1 = eigen(2, 1, 0.04)[0]; E2 = eigen(2, 1, 0.02)[0]
        print(f"\nRichardson (2p): E(0.04)={E1:.12f}  E(0.02)={E2:.12f}  E_R={(16*E2-E1)/15:.12f}  err={abs((16*E2-E1)/15+0.125):.1e}")
        # box truncation
        print("Box truncation (h=0.01), n=3,l=0:")
        for R in (25, 30, 40, 50, 60, 80, 100, 120):
            print(f"  R={R:3d}: |dE| = {abs(eigen(3, 0, 0.01, R=float(R))[0] + 0.5/9):.2e}")

        # ---------------- figures
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.9))
        for i, (n, l) in enumerate(((1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2))):
            u, r = states[n, l]; sel = r < 25
            ax[0].plot(r[sel], u[sel] ** 2, color=C[i], lw=2, label=f"{n}{'spd'[l]}")
            ax[0].plot(r[sel][::60], (r * R_exact(n, l, r))[sel][::60] ** 2, "o", ms=2.5, color="#333333")
        ax[0].set(xlim=(0, 25))
        ax[0].set(xlabel="r (Bohr radii)", ylabel=r"$|u_{nl}(r)|^2=r^2|R_{nl}|^2$",
                  title="(a) Radial densities (lines: Numerov, dots: Laguerre exact)")
        ax[0].legend(frameon=False, fontsize=8, ncol=2)
        for i, (n, l) in enumerate(((1, 0), (2, 1), (3, 2), (3, 0))):
            u, r = states[n, l]
            ax[1].semilogy(r, abs(u - r * R_exact(n, l, r)) + 1e-18, color=C[i], lw=1.2, label=f"{n}{'spd'[l]}")
        ax[1].set(xlim=(0, 60), ylim=(1e-15, 1e-8), xlabel="r", ylabel=r"$|u_{num}-u_{exact}|$", title="(b) Pointwise error, h = 0.01")
        ax[1].legend(frameon=False, fontsize=8, ncol=4)
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch1_hydrogen.png", dpi=170)

        fig, ax = plt.subplots(figsize=(6.6, 5.4))
        for i, c in enumerate(cases):
            ax.loglog(hs, err[c[0], c[1], "naive"], "s--", color=C[i], lw=1.5, ms=5, label=f"{c[0]}{'spd'[c[1]]}: naive start $u_1=h^{{l+1}}$")
            ax.loglog(hs, err[c[0], c[1], "Frobenius"], "o-", color=C[i], lw=2, ms=5, label=f"{c[0]}{'spd'[c[1]]}: Frobenius start")
        ax.loglog(hs, err[1, 0, "Frobenius"][0] * (hs / hs[0]) ** 4, ":", color="#888888", label=r"$\propto h^4$")
        ax.loglog(hs, err[1, 0, "naive"][0] * (hs / hs[0]) ** 2, "-.", color="#888888", label=r"$\propto h^2$")
        ax.set(xlabel="h", ylabel=r"$|E_{nl}+1/2n^2|$", title="Hydrogen: convergence and the effect of the start")
        ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2); style(ax)
        fig.tight_layout(); fig.savefig("ch1_convergence.png", dpi=170)


    if __name__ == "__main__":
        partA(); partB()

## 1.6 Fortran 2008 code

File: `ch1_laguerre_hydrogen.f90`

    !=======================================================================
    ! Chapter 1 -- LAGUERRE POLYNOMIALS and the HYDROGEN ATOM  (Fortran 2008)
    ! Part A: L_n^(a)(x) by recurrence and by explicit sum, Gauss-Laguerre
    !         nodes/weights by Newton, orthogonality check, quadrature errors
    ! Part B: radial Schroedinger equation for hydrogen (atomic units, Z=1)
    !         u'' = [l(l+1)/r^2 - 2/r - 2E] u ,   E_n = -1/(2n^2)
    !         Numerov, two-sided shooting, Frobenius start, Wronskian matching
    ! Output: screen tables + ch1_f_states.dat, ch1_f_conv.dat
    ! Compile: gfortran -O2 -o ch1 ch1_laguerre_hydrogen.f90 && ./ch1
    !=======================================================================
    module laguerre_mod
      implicit none
      integer,  parameter :: dp = kind(1.0d0)
      real(dp), parameter :: pi = 3.141592653589793238_dp
    contains
      ! L_0..L_n^(a)(x) by (k+1)L_{k+1} = (2k+1+a-x)L_k - (k+a)L_{k-1}
      subroutine lag_rec(n, a, x, L)
        integer,  intent(in)  :: n
        real(dp), intent(in)  :: a, x
        real(dp), intent(out) :: L(0:n)
        integer :: k
        L(0) = 1.0_dp
        if (n >= 1) L(1) = 1.0_dp + a - x
        do k = 1, n-1
           L(k+1) = ((2*k + 1 + a - x)*L(k) - (k + a)*L(k-1))/(k + 1)
        end do
      end subroutine lag_rec

      real(dp) function lag(n, a, x)
        integer,  intent(in) :: n
        real(dp), intent(in) :: a, x
        real(dp) :: L(0:max(n,1))
        call lag_rec(max(n,1), a, x, L); lag = L(n)
      end function lag

      ! explicit sum  sum_k (-1)^k C(n+a,n-k) x^k/k!   (suffers cancellation)
      real(dp) function lag_sum(n, a, x)
        integer,  intent(in) :: n
        real(dp), intent(in) :: a, x
        integer :: k
        lag_sum = 0.0_dp
        do k = 0, n
           lag_sum = lag_sum + (-1)**k*exp(log_gamma(n+a+1) - log_gamma(real(n-k+1,dp)) &
                     - log_gamma(a+k+1) - log_gamma(real(k+1,dp)))*x**k
        end do
      end function lag_sum

      ! Gauss-Laguerre: Newton on L_n^(a) with Stroud-Secrest initial guesses
      subroutine gauss_laguerre(n, a, x, w)
        integer,  intent(in)  :: n
        real(dp), intent(in)  :: a
        real(dp), intent(out) :: x(n), w(n)
        real(dp) :: z, dz, L(0:n+1), dL
        integer  :: i, it, ai
        do i = 1, n
           if (i == 1) then
              z = (1 + a)*(3 + 0.92_dp*a)/(1 + 2.4_dp*n + 1.8_dp*a)
           else if (i == 2) then
              z = x(1) + (15 + 6.25_dp*a)/(1 + 0.9_dp*a + 2.5_dp*n)
           else
              ai = i - 2
              z = x(i-1) + ((1 + 2.55_dp*ai)/(1.9_dp*ai) + 1.26_dp*ai*a/(1 + 3.5_dp*ai)) &
                  *(x(i-1) - x(i-2))/(1 + 0.3_dp*a)
           end if
           do it = 1, 100
              call lag_rec(n, a, z, L(0:n))
              dL = (n*L(n) - (n + a)*L(n-1))/z
              dz = L(n)/dL; z = z - dz
              if (abs(dz) < 1.0d-15*max(1.0_dp, z)) exit
           end do
           x(i) = z
           call lag_rec(n+1, a, z, L)
           w(i) = exp(log_gamma(n+a+1) - log_gamma(real(n+1,dp)))*z/((n+1)**2*L(n+1)**2)
        end do
      end subroutine gauss_laguerre
    end module laguerre_mod

    module hydrogen_mod
      use laguerre_mod
      implicit none
    contains
      ! normalised exact radial function u = r R_nl, using the Laguerre recurrence
      real(dp) function u_exact(n, l, r)
        integer,  intent(in) :: n, l
        real(dp), intent(in) :: r
        real(dp) :: rho, nrm
        rho = 2*r/n
        nrm = sqrt((2.0_dp/n)**3*exp(log_gamma(real(n-l,dp)) - log_gamma(real(n+l+1,dp)))/(2*n))
        u_exact = r*nrm*exp(-rho/2)*rho**l*lag(n-l-1, real(2*l+1,dp), rho)
      end function u_exact

      ! Frobenius series  u = r^{l+1} sum a_k r^k
      real(dp) function frob(r, l, E)
        real(dp), intent(in) :: r, E
        integer,  intent(in) :: l
        real(dp) :: a(0:39), s, p
        integer  :: k
        a(0) = 1.0_dp; a(1) = -2.0_dp/(2*l + 2)
        do k = 2, 39
           a(k) = (-2*a(k-1) - 2*E*a(k-2))/(k*(k + 2*l + 1))
        end do
        s = 0.0_dp; p = 1.0_dp
        do k = 0, 39
           s = s + a(k)*p; p = p*r
        end do
        frob = r**(l+1)*s
      end function frob

      real(dp) function simpson(y, h, n)
        integer,  intent(in) :: n
        real(dp), intent(in) :: y(0:n), h
        simpson = h/3*(y(0) + y(n) + 4*sum(y(1:n-1:2)) + 2*sum(y(2:n-2:2)))
      end function simpson

      ! two-sided shooting; naive = .true. -> textbook start u0=0, u1=h^(l+1)
      subroutine shoot(E, l, h, N, naive, D, u)
        real(dp), intent(in)  :: E, h
        integer,  intent(in)  :: l, N
        logical,  intent(in)  :: naive
        real(dp), intent(out) :: D, u(0:N)
        real(dp) :: r(0:N), c(0:N), pL(0:N), pR(0:N), rt, sL, sR
        integer  :: j, m, js
        r = [(j*h, j=0,N)]
        c(0) = 1.0_dp
        c(1:N) = 1 + h*h*(2*E + 2/r(1:N) - l*(l+1)/r(1:N)**2)/12
        rt = (1 + sqrt(max(1 + 2*E*l*(l+1), 0.0_dp)))/(-2*E)
        m = min(max(nint(rt/h), nint(0.25_dp/h)+4), N-3)
        pL = 0.0_dp
        if (naive) then
           js = 0; pL(1) = h**(l+1)
        else
           js = max(1, nint(0.25_dp/h))                    ! Frobenius start at r_s = 0.25
           do j = 0, js+1
              pL(j) = frob(r(j), l, E)
           end do
        end if
        do j = js+1, m
           pL(j+1) = ((12 - 10*c(j))*pL(j) - c(j-1)*pL(j-1))/c(j+1)
        end do
        pR = 0.0_dp; pR(N-1) = 1.0d-30
        do j = N-1, m, -1
           pR(j-1) = ((12 - 10*c(j))*pR(j) - c(j+1)*pR(j+1))/c(j-1)
        end do
        sL = maxval(abs(pL(0:m+1))); sR = maxval(abs(pR(m-1:N)))
        pL = pL/sL; pR = pR/sR
        D = pL(m+1)*pR(m) - pL(m)*pR(m+1)
        u(0:m) = pL(0:m); u(m+1:N) = pR(m+1:N)*pL(m)/pR(m)
      end subroutine shoot

      subroutine eigen(n, l, h, naive, E, u, Nout)
        integer,  intent(in)  :: n, l
        real(dp), intent(in)  :: h
        logical,  intent(in)  :: naive
        real(dp), intent(out) :: E
        real(dp), allocatable, intent(out) :: u(:)
        integer,  intent(out) :: Nout
        real(dp) :: a, b, fa, fm, mid, Ex, D
        integer  :: it
        Ex = -0.5_dp/n**2
        Nout = nint(40.0_dp*n/h); Nout = Nout + mod(Nout, 2)
        allocate(u(0:Nout))
        a = 1.25_dp*Ex; b = 0.75_dp*Ex
        call shoot(a, l, h, Nout, naive, fa, u)
        do it = 1, 60
           mid = 0.5_dp*(a + b)
           call shoot(mid, l, h, Nout, naive, fm, u)
           if (sign(1.0_dp, fm) == sign(1.0_dp, fa)) then
              a = mid; fa = fm
           else
              b = mid
           end if
        end do
        E = 0.5_dp*(a + b)
        call shoot(E, l, h, Nout, naive, D, u)
        u = u/sqrt(simpson(u*u, h, Nout))
      end subroutine eigen
    end module hydrogen_mod

    program ch1
      use laguerre_mod
      use hydrogen_mod
      implicit none
      real(dp) :: xq(40), wq(40), Lm(0:12), G(0:12,0:12), hn, maxo, E, x
      real(dp), allocatable :: u(:)
      real(dp) :: hs(5) = [0.08_dp, 0.04_dp, 0.02_dp, 0.01_dp, 0.005_dp], errn(5), errf(5)
      real(dp) :: rexp, vexp, mx, rr
      integer  :: i, j, k, n, l, ng, cases(2,3)
      integer  :: nlist(6) = [1, 2, 2, 3, 3, 3], llist(6) = [0, 0, 1, 0, 1, 2]
      real(dp) :: xs(4) = [0.5_dp, 5.0_dp, 20.0_dp, 60.0_dp]

      print '(a)', repeat('=',78)
      print '(a)', 'PART A  Laguerre polynomials (Fortran)'
      print '(a)', repeat('=',78)
      print '(a)', 'L_30^(1)(x): recurrence vs explicit sum (difference shows the cancellation of the sum)'
      do i = 1, 4
         x = xs(i)
         print '(a,f5.1,a,es24.15,a,es24.15,a,es9.2)', ' x=', x, '  rec=', lag(30, 1.0_dp, x), &
              '  sum=', lag_sum(30, 1.0_dp, x), '  rel.diff=', abs(lag_sum(30,1.0_dp,x)/lag(30,1.0_dp,x) - 1)
      end do
      call gauss_laguerre(40, 2.0_dp, xq, wq)
      G = 0.0_dp
      do k = 1, 40
         call lag_rec(12, 2.0_dp, xq(k), Lm)
         do i = 0, 12
            do j = 0, 12
               G(i,j) = G(i,j) + wq(k)*Lm(i)*Lm(j)
            end do
         end do
      end do
      maxo = 0.0_dp
      do i = 0, 12
         do j = 0, 12
            hn = sqrt(exp(log_gamma(i+3.0_dp) - log_gamma(i+1.0_dp))*exp(log_gamma(j+3.0_dp) - log_gamma(j+1.0_dp)))
            maxo = max(maxo, abs(G(i,j)/hn - merge(1.0_dp, 0.0_dp, i == j)))
         end do
      end do
      print '(a,es9.2)', ' orthogonality a=2, n,m<=12, 40-point Gauss-Laguerre: max|G/h - delta| = ', maxo
      print '(a)', ' Gauss-Laguerre errors for int e^-x cos x = 1/2 and int e^-x sqrt(x) = sqrt(pi)/2:'
      do n = 4, 40, 6
         call gauss_laguerre(n, 0.0_dp, xq(1:n), wq(1:n))
         print '(a,i3,a,es10.2,a,es10.2)', '   n=', n, '  cos: ', abs(sum(wq(1:n)*cos(xq(1:n))) - 0.5_dp), &
              '   sqrt: ', abs(sum(wq(1:n)*sqrt(xq(1:n))) - sqrt(pi)/2)
      end do

      print '(/a)', repeat('=',78)
      print '(a)', 'PART B  Hydrogen atom, Numerov h = 0.01, R = 40 n, Frobenius start'
      print '(a)', repeat('=',78)
      print '(a2,a3,a17,a14,a10,a16,a12,a10,a10,a11)', 'n', 'l', 'E Numerov', 'E exact', '|dE|', 'norm', &
           'max|u-ue|', '<r>', '<r>ex', '<V>/2E'
      open(10, file='ch1_f_states.dat', status='replace')
      do i = 1, 6
         n = nlist(i); l = llist(i)
         call eigen(n, l, 0.01_dp, .false., E, u, ng)
         mx = 0.0_dp
         if (sum(u*[(u_exact(n,l,k*0.01_dp), k=0,ng)]) < 0) u = -u     ! fix arbitrary sign
         do j = 0, ng
            rr = j*0.01_dp
            mx = max(mx, abs(u(j) - u_exact(n, l, rr)))
         end do
         rexp = simpson(u*u*[(j*0.01_dp, j=0,ng)], 0.01_dp, ng)
         vexp = -simpson([0.0_dp, u(1:ng)**2/[(j*0.01_dp, j=1,ng)]], 0.01_dp, ng)
         print '(i2,i3,f17.12,f14.10,es10.1,f16.12,es12.1,f10.5,f10.5,f11.7)', n, l, E, -0.5_dp/n**2, &
              abs(E + 0.5_dp/n**2), simpson(u*u, 0.01_dp, ng), mx, rexp, (3*n*n - l*(l+1))/2.0_dp, vexp/(2*E)
         write(10,'(2i3,2es24.15)') n, l, E, abs(E + 0.5_dp/n**2)
         deallocate(u)
      end do
      close(10)

      cases = reshape([1,0, 2,1, 3,2], [2,3])
      open(11, file='ch1_f_conv.dat', status='replace')
      print '(/a)', 'Eigenvalue error vs h: naive start u1 = h^(l+1)  |  Frobenius start'
      do k = 1, 3
         n = cases(1,k); l = cases(2,k)
         do i = 1, 5
            call eigen(n, l, hs(i), .true.,  E, u, ng); errn(i) = abs(E + 0.5_dp/n**2); deallocate(u)
            call eigen(n, l, hs(i), .false., E, u, ng); errf(i) = abs(E + 0.5_dp/n**2); deallocate(u)
            write(11,'(2i3,3es16.7)') n, l, hs(i), errn(i), errf(i)
         end do
         print '(a,i1,a,i1,a,5es10.2)', ' (', n, ',', l, ') naive    : ', errn
         print '(a,i1,a,i1,a,5es10.2)', ' (', n, ',', l, ') Frobenius: ', errf
      end do
      close(11)
    end program ch1

## 1.7 Results, normalisation and verification

**Part A.** $`L_{30}^{(1)}(x)`$ against a 50-digit reference:

| **x** | **recurrence** | **rel. error recurrence** | **rel. error explicit sum** |
|---:|---:|---:|---:|
| 0.5 | 2.163585262160450 | 1.2e-15 | 1.9e-12 |
| 5 | −4.516468178217739 | 5.9e-16 | 2.7e-07 |
| 20 | −1624.339169078655 | 1.4e-16 | 6.9e-02 |
| 60 | 4.650827778222133e+11 | 2.6e-16 | 2.3e-01 |

Further checks: the 20-point Gauss–Laguerre nodes from Newton and from Golub–Welsch agree to $`3.6 \times 10^{- 14}`$, $`\sum w_{i} = 1`$ to $`10^{- 14}`$; orthogonality of $`L_{0}^{(2)}\ldots L_{12}^{(2)}`$ with a 40-point rule holds to $`2.8 \times 10^{- 14}`$; agreement with SciPy `eval_genlaguerre` to $`1.4 \times 10^{- 14}`$. A 20-point rule integrates $`x^{39}e^{- x}`$ exactly ($`4 \times 10^{- 16}`$) but not $`x^{40}e^{- x}`$ ($`7 \times 10^{- 12}`$), as the theory of Gaussian quadrature predicts.

**Part B.** Hydrogen, $`h = 0.01`$, Frobenius start:

| **n** | **l** | **E Numerov** | **E exact** | **\|ΔE\|** | **∫u²dr** | **max\|u − u_ex\|** | **⟨r⟩** | **⟨r⟩ exact** | **⟨V⟩/2E** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0 | −0.500000000093 | −0.5 | 9.3e-11 | 1.000000000000 | 9.4e-10 | 1.50000 | 1.5 | 1.0000000 |
| 2 | 0 | −0.125000000001 | −0.125 | 1.4e-12 | 1.000000000000 | 7.1e-11 | 6.00000 | 6 | 1.0000000 |
| 2 | 1 | −0.124999999999 | −0.125 | 1.5e-12 | 1.000000000000 | 8.2e-12 | 5.00000 | 5 | 1.0000000 |
| 3 | 0 | −0.055555555556 | −1/18 | 1.9e-13 | 1.000000000000 | 1.6e-11 | 13.50000 | 13.5 | 1.0000000 |
| 3 | 1 | −0.055555555555 | −1/18 | 5.2e-13 | 1.000000000000 | 8.3e-12 | 12.50000 | 12.5 | 1.0000000 |
| 3 | 2 | −0.055555555556 | −1/18 | 1.8e-13 | 1.000000000000 | 1.6e-12 | 10.50000 | 10.5 | 1.0000000 |
| 4 | 3 | −0.031250000000 | −1/32 | 1.0e-13 | 1.000000000000 | 3.1e-12 | 18.00000 | 18 | 1.0000000 |

The energy scan finds, for each $`l`$, exactly the levels $`n = l + 1,l + 2,\ldots`$ — the $`l`$**-degeneracy** of the Coulomb problem is reproduced. States of equal $`l`$ are orthogonal (below $`10^{- 9}`$), and the virial theorem holds to 7 digits.

<figure>
<img src="docs/special-functions/media/media/image8.png" style="width:5.83333in;height:2.275in" alt="(a) Radial probability densities u_{nl}^2 (lines: Numerov; dots: exact functions built from the Laguerre recurrence). (b) Pointwise error at h = 0.01." />
<figcaption><p>(a) Radial probability densities <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msubsup><mi>u</mi><mrow><mi>n</mi><mi>l</mi></mrow><mn>2</mn></msubsup><annotation encoding="application/x-tex">u_{nl}^{2}</annotation></semantics></math> (lines: Numerov; dots: exact functions built from the Laguerre recurrence). (b) Pointwise error at <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>h</mi><mo>=</mo><mn>0.01</mn></mrow><annotation encoding="application/x-tex">h = 0.01</annotation></semantics></math>.</p></figcaption>
</figure>

## 1.8 Error analysis and convergence

<figure>
<img src="docs/special-functions/media/media/image9.png" style="width:5.83333in;height:2.21667in" alt="(a) L_{30}^{(1)}: the explicit sum loses all accuracy for x\gtrsim 15, the recurrence stays at round-off level. (b) Gauss–Laguerre quadrature: exponential convergence for the entire function \cos x, slower for 1/(1+x) (pole at x=-1), and only algebraic (\propto n^{-1.5}) for \sqrt x, whose derivative is singular at the end point." />
<figcaption><p>(a) <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msubsup><mi>L</mi><mn>30</mn><mrow><mo stretchy="false" form="prefix">(</mo><mn>1</mn><mo stretchy="false" form="postfix">)</mo></mrow></msubsup><annotation encoding="application/x-tex">L_{30}^{(1)}</annotation></semantics></math>: the explicit sum loses all accuracy for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>x</mi><mo>≳</mo><mn>15</mn></mrow><annotation encoding="application/x-tex">x \gtrsim 15</annotation></semantics></math>, the recurrence stays at round-off level. (b) Gauss–Laguerre quadrature: exponential convergence for the entire function <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>c</mi><mi>o</mi><mi>s</mi><mi>x</mi></mrow><annotation encoding="application/x-tex">cosx</annotation></semantics></math>, slower for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mn>1</mn><mi>/</mi><mo stretchy="false" form="prefix">(</mo><mn>1</mn><mo>+</mo><mi>x</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">1/(1 + x)</annotation></semantics></math> (pole at <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>x</mi><mo>=</mo><mi>−</mi><mn>1</mn></mrow><annotation encoding="application/x-tex">x = - 1</annotation></semantics></math>), and only algebraic (<math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mo>∝</mo><msup><mi>n</mi><mrow><mi>−</mi><mn>1.5</mn></mrow></msup></mrow><annotation encoding="application/x-tex">\propto n^{- 1.5}</annotation></semantics></math>) for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msqrt><mi>x</mi></msqrt><annotation encoding="application/x-tex">\sqrt{x}</annotation></semantics></math>, whose derivative is singular at the end point.</p></figcaption>
</figure>

**Discretisation error and the start (Part B).**

| **h** | **1s naive** | **1s Frobenius** | **2p naive** | **2p Frobenius** | **3d naive** | **3d Frobenius** |
|---:|---:|---:|---:|---:|---:|---:|
| 0.08 | 1.96e-03 | 3.73e-07 | 1.52e-06 | 6.63e-09 | 1.17e-10 | 1.17e-10 |
| 0.04 | 5.11e-04 | 2.37e-08 | 1.92e-07 | 4.15e-10 | 7.34e-12 | 7.34e-12 |
| 0.02 | 1.31e-04 | 1.47e-09 | 2.42e-08 | 2.59e-11 | 3.97e-13 | 3.87e-13 |
| 0.01 | 3.30e-05 | 9.25e-11 | 3.03e-09 | 1.47e-12 | 2.06e-13 | 1.85e-13 |
| 0.005 | 8.29e-06 | 5.23e-12 | 3.80e-10 | 1.60e-13 | 4.17e-13 | 5.28e-13 |
| **order** | **1.97** | **4.02** | **2.99** | **4.00** | 3.99 | 3.99 |

<figure>
<img src="docs/special-functions/media/media/image10.png" style="width:4.2in;height:3.43636in" alt="Hydrogen: convergence of the energy for the naive and the Frobenius start." />
<figcaption aria-hidden="true"><p>Hydrogen: convergence of the energy for the naive and the Frobenius start.</p></figcaption>
</figure>

Interpretation (Part 0): $`u`$ is analytic, so the stencil itself is fine; but the naive start sets $`c_{0}u_{0} = 0`$ although $`\lim_{r \rightarrow 0}k^{2}u = 2Zu'(0) \neq 0`$ for $`l = 0`$ and $`= - l(l + 1)\, u''(0)/2 \neq 0`$ for $`l = 1`$. The resulting defect excites the irregular solution with relative amplitude $`h^{2l + 1} \times \delta`$, giving order 2 for s states and 3 for p states. For $`l \geq 2`$ the limit vanishes and the naive start is harmless. With the Frobenius start the order is 4 for all $`l`$, until the round-off floor ($`\sim 2 \times 10^{- 13}`$) is reached.

**Richardson extrapolation** (2p): $`E(0.04) = - 0.124999999585`$, $`E(0.02) = - 0.124999999974`$, $`E_{R} = - 0.125000000000`$ (error $`8 \times 10^{- 15}`$).

**Box truncation** ($`3s`$, $`h = 0.01`$): replacing $`u(\infty) = 0`$ by $`u(R) = 0`$ gives $`|\Delta E| = 9.6 \times 10^{- 4}`$ ($`R = 25`$), $`1.3 \times 10^{- 6}`$ ($`R = 40`$), $`3.3 \times 10^{- 11}`$ ($`R = 60`$), $`2 \times 10^{- 13}`$ ($`R \geq 80`$). The decay is $`\propto R^{2n}e^{- 2R/n}`$, which motivates the choice $`R = 40n`$.

## 1.9 Exercises

1.  **Exactness of Gauss–Laguerre.** Show that an $`n`$-point rule integrates $`x^{k}e^{- x}`$ exactly for $`k \leq 2n - 1`$. Verify numerically for $`n = 20`$. *Answer:* relative error $`4 \times 10^{- 16}`$ for $`k = 39`$ and $`7 \times 10^{- 12}`$ for $`k = 40`$.
2.  **Cancellation in the explicit sum.** Estimate the largest term of the explicit sum of $`L_{30}^{(1)}(x)`$ and explain why the relative error at $`x = 60`$ is of order $`10^{- 1}`$. *Hint:* the largest term is $`\approx x^{k}/k! \cdot \binom{31}{30 - k}`$ near $`k \approx x`$; compare with $`\left| L_{30}^{(1)}(60) \right| \approx 4.7 \times 10^{11}`$ and machine precision.
3.  $`\langle r^{2}\rangle`$**.** Compute $`\langle r^{2}\rangle`$ for the $`3d`$ state with the program and compare with $`\frac{n^{2}}{2}\left\lbrack 5n^{2} + 1 - 3l(l + 1) \right\rbrack`$. *Answer:* 125.999999999 vs 126.
4.  **Hydrogen-like ions.** Generalise the code to nuclear charge $`Z`$ (change $`2/r \rightarrow 2Z/r`$ in $`k^{2}`$, in the Frobenius recurrence and in $`R_{nl}`$). Verify $`E_{n} = - Z^{2}/2n^{2}`$ for He$`^{+}`$ ($`Z = 2`$), and explain why the box can be taken $`Z`$ times smaller.
5.  **Screened Coulomb (Yukawa) potential** $`V = - e^{- r/D}/r`$, $`D = 10`$. There is no closed form. Use the Coulomb Frobenius series with $`E \rightarrow E + 1/D`$ (why?) and compute the ground state for $`h = 0.02`$ and $`0.01`$, then extrapolate. *Answer:* $`E(0.02) = - 0.40706410`$, $`E(0.01) = - 0.40705880`$, Richardson $`E_{0} = - 0.4070585`$ (compare: $`- 0.5`$ unscreened; first-order perturbation $`- 0.5 + 1/D = - 0.4`$).
6.  **Naive start, theory.** Show that $`\lim_{r \rightarrow 0}\left( k^{2}u \right)`$ equals $`2Z`$ for $`l = 0`$ (with $`u'(0) = 1`$) and $`- 2a`$ for $`l = 1`$ with $`u = ar^{2} + \ldots`$, and use the argument of Part 0 to predict orders 2 and 3.
