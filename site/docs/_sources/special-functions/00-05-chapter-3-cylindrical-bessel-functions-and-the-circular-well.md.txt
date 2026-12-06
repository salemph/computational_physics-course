# Chapter 3 — Cylindrical Bessel functions and the circular well

## 3.1 The function

Bessel’s equation of order $`\nu`$ (DLMF §10.2; Watson 1944, ch. 3)

$$
x^{2}y'' + x\, y' + \left( x^{2} - \nu^{2} \right)\, y = 0
$$python

has the solution regular at the origin

$$
J_{\nu}(x) = \sum_{k = 0}^{\infty}\frac{( - 1)^{k}}{k!\,\Gamma(k + \nu + 1)}(\frac{x}{2})^{2k + \nu}
$$python

and a second solution $`Y_{\nu}`$ that is singular at $`x = 0`$ ($`Y_{0} \sim \frac{2}{\pi}\ln x`$, $`Y_{n} \sim - \frac{(n - 1)!}{\pi}(2/x)^{n}`$). For integer $`n`$ (DLMF §10.6, §10.9, §10.12, §10.17, §10.21; Watson 1944; Arfken et al. 2013, ch. 14):

- Recurrences: $`J_{n - 1} + J_{n + 1} = \frac{2n}{x}J_{n}`$, $`\ J_{n - 1} - J_{n + 1} = 2J_{n}'`$.
- Integral representation (Bessel): $`J_{n}(x) = \frac{1}{\pi}\int_{0}^{\pi}\cos\left( n\tau - x\sin\tau \right)\, d\tau`$.
- Generating function and Jacobi–Anger expansion: $`e^{ix\sin\phi} = \sum_{n}^{}J_{n}(x)e^{in\phi}`$, hence $`1 = J_{0} + 2\sum_{k \geq 1}^{}J_{2k}`$ and $`\cos x = J_{0} - 2J_{2} + 2J_{4} - \ldots`$
- Asymptotics: $`J_{n}(x) \approx \sqrt{2/\pi x}\cos(x - n\pi/2 - \pi/4)`$ for $`x \gg n`$; $`J_{n}(x) \approx (x/2)^{n}/n!`$ for $`x \ll \sqrt{n + 1}`$.
- Zeros $`j_{n,s}`$ (McMahon): $`j_{n,s} \approx \beta - \frac{\mu - 1}{8\beta} - \frac{4(\mu - 1)(7\mu - 31)}{3(8\beta)^{3}}`$, $`\beta = \left( s + \frac{n}{2} - \frac{1}{4} \right)\pi`$, $`\mu = 4n^{2}`$.
- Orthogonality on $`\lbrack 0,1\rbrack`$: $`\int_{0}^{1}J_{n}\left( j_{n,s}r \right)J_{n}\left( j_{n,s'}r \right)\, r\, dr = \frac{1}{2}J_{n + 1}\left( j_{n,s} \right)^{2}\,\delta_{ss'}`$.

<figure>
<img src="docs/special-functions/media/media/image16.png" style="width:5.83333in;height:2.21667in" alt="J_n with its first zeros, and the singular second solution Y_n." />
<figcaption><p><math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>J</mi><mi>n</mi></msub><annotation encoding="application/x-tex">J_{n}</annotation></semantics></math> with its first zeros, and the singular second solution <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>Y</mi><mi>n</mi></msub><annotation encoding="application/x-tex">Y_{n}</annotation></semantics></math>.</p></figcaption>
</figure>

## 3.2 The physics: circular infinite well

A particle confined to a disc of radius $`a = 1`$ (a “quantum corral”, a cylindrical waveguide, a drum) obeys $`- \frac{1}{2}\nabla^{2}\psi = E\psi`$ with $`\psi = 0`$ at $`r = 1`$. Separation $`\psi = R(r)e^{im\phi}`$ gives Bessel’s equation in $`kr`$, $`k = \sqrt{2E}`$; regularity at the origin selects $`J_{m}`$ and the boundary condition gives

$$
E_{m,s} = \frac{j_{m,s}^{2}}{2},\quad\quad R_{m,s}(r) = \frac{\sqrt{2}\, J_{m}\left( j_{m,s}r \right)}{\left| J_{m + 1}\left( j_{m,s} \right) \right|}\quad\left( \int_{0}^{1}R^{2}\, r\, dr = 1 \right).
$$python

States with $`m \neq 0`$ are doubly degenerate ($`\pm m`$). Exact check: $`\langle r^{2}\rangle = \frac{1}{3} + \frac{2\left( m^{2} - 1 \right)}{3j_{m,s}^{2}}`$ (follows from the Bessel-function integrals of Watson 1944, §5.11).

## 3.3 Analytical scheme

**Part A — computing** $`J_{n}(x)`$**.**

1.  Power series — accurate for small $`x`$, but its terms reach $`\sim e^{x}/\sqrt{x}`$ while the sum is $`O\left( x^{- 1/2} \right)`$: cancellation for large $`x`$.
2.  Forward recurrence from $`J_{0},J_{1}`$ — **unstable** for $`n > x`$ ($`J_{n}`$ is minimal).
3.  **Miller’s algorithm** (recommended): choose even $`M > max(n,x) + \sqrt{64\max(n,x)} + 10`$, set $`f_{M + 1} = 0`$, $`f_{M} = 10^{- 30}`$, recur downwards with rescaling, normalise by $`f_{0} + 2\sum f_{2k}`$.
4.  Trapezoid rule on the Bessel integral: the integrand is smooth and periodic, so the trapezoid rule converges **geometrically** once the number of panels exceeds $`\approx x + n`$.
5.  Zeros: McMahon start, Newton with $`J_{n}' = \left( J_{n - 1} - J_{n + 1} \right)/2`$.

**Part B — Numerov.** $`u = \sqrt{r}\, R`$:

$$
u'' + \left\lbrack 2E - \frac{m^{2} - \frac{1}{4}}{r^{2}} \right\rbrack u = 0,\quad u(1) = 0,\quad u = r^{m + 1/2}\sum_{k}^{}a_{k}r^{2k},\ \ 2k(2k + 2m)\, a_{k} = - 2E\, a_{k - 1}.
$$

Outward shooting from the Frobenius values on $`\left\lbrack 0,r_{s} + h \right\rbrack`$ ($`r_{s} = 1/8`$, or the first two nodes for comparison) to $`r = 1`$; bisection on the sign of $`F(E) = u_{N}(E)`$ in $`\lbrack 0.85,1.15\rbrack \times j_{m,s}^{2}/2`$, with the zeros from Part A.

## 3.4 Logic chart

<figure>
<img src="docs/special-functions/media/media/image17.png" style="width:3.20833in;height:6.14889in" alt="Logic chart common to Chapters 3 and 4 (Part B)." />
<figcaption aria-hidden="true"><p>Logic chart common to Chapters 3 and 4 (Part B).</p></figcaption>
</figure>

## 3.5 Python 3 code

File: `ch3_bessel_circular.py`

    #!/usr/bin/env python3
    """
    Chapter 3 -- BESSEL FUNCTIONS J_n (cylindrical) and the CIRCULAR INFINITE WELL
    ==============================================================================
    Part A : computation of J_n(x)
             * power series                                  DLMF §10.2  (cancellation)
             * forward recurrence  J_{n+1} = (2n/x) J_n - J_{n-1}   DLMF §10.6 (unstable n > x)
             * Miller backward recurrence + normalisation
               J_0 + 2 sum J_{2k} = 1                        DLMF §3.6(iii), §10.12
             * trapezoid on the Bessel integral               DLMF §10.9 (geometric convergence)
             * zeros j_{n,s}: McMahon asymptotics + Newton   DLMF §10.21
             * verification: mpmath 50-digit reference, Jacobi-Anger identity
               cos x = J_0 - 2 J_2 + 2 J_4 - ...  (DLMF §10.12), scipy.special.jv
    Part B : particle in a circular infinite well of radius 1 (hbar = m = 1)
             psi = R(r) e^{i m phi},  u = sqrt(r) R :
             u'' + [ 2E - (m^2 - 1/4)/r^2 ] u = 0 ,  u(1) = 0 ,  u ~ r^{m+1/2}
             exact  E_{m,s} = j_{m,s}^2 / 2 ,  R = J_m(j r) sqrt(2)/|J_{m+1}(j)|
             Numerov outward shooting with Frobenius start at r_s, bisection on u(1)
             * verification: normalisation int R^2 r dr = 1, comparison with J_m,
               orthogonality, energies vs zeros computed in Part A
             * error analysis: start at first nodes (order 2m, no convergence for m=0)
               vs fixed r_s (order 4); Richardson
    Outputs: tables + ch3_functions.png, ch3_partA_errors.png, ch3_well.png, ch3_convergence.png
    """
    import numpy as np
    from math import factorial, lgamma, exp
    import mpmath as mp
    from scipy.special import jv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#7a5cd6"]
    mp.mp.dps = 50


    def style(ax):
        ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25, which="both")


    # ============================================================ PART A
    def J_series(n, x, kmax=200):
        """J_n(x) = sum_k (-1)^k (x/2)^{2k+n} / (k! (k+n)!)"""
        x = float(x); s = 0.0
        term = (x / 2) ** n / factorial(n)
        for k in range(kmax):
            s += term
            term *= -(x / 2) ** 2 / ((k + 1) * (k + 1 + n))
            if abs(term) < 1e-17 * abs(s) and k > x: break
        return s


    def J_forward(nmax, x, J0, J1):
        J = np.zeros(nmax + 1); J[0], J[1] = J0, J1
        for n in range(1, nmax):
            J[n + 1] = 2 * n / x * J[n] - J[n - 1]
        return J


    def miller_start(nmax, x, digits=16):
        """starting index for Miller's algorithm (Numerical Recipes style + margin)"""
        return 2 * ((max(nmax, int(x)) + int(np.sqrt(digits * 4 * max(nmax, int(x), 1))) + 10) // 2)


    def J_miller(nmax, x, M=None):
        """J_0..J_nmax(x) by backward recurrence from M (even), normalised with
           J_0 + 2 (J_2 + J_4 + ...) = 1.  Valid for x > 0."""
        if M is None: M = miller_start(nmax, x)
        M += M % 2
        f = np.zeros(M + 2); f[M + 1] = 0.0; f[M] = 1e-30
        for n in range(M, 0, -1):
            f[n - 1] = 2 * n / x * f[n] - f[n + 1]
            if abs(f[n - 1]) > 1e250:                     # rescale to avoid overflow
                f[n - 1:] *= 1e-250
        norm = f[0] + 2 * f[2:M + 1:2].sum()
        return f[:nmax + 1] / norm


    def J_trapezoid(n, x, K):
        """J_n(x) = (1/pi) int_0^pi cos(n t - x sin t) dt with K-panel trapezoid"""
        t = np.linspace(0, np.pi, K + 1)
        f = np.cos(n * t - x * np.sin(t))
        return (f.sum() - 0.5 * (f[0] + f[-1])) / K


    def J(n, x):
        """recommended: Miller for x>0, J_n(0)=delta"""
        if x == 0: return 1.0 if n == 0 else 0.0
        return J_miller(n + 1, x)[n]


    def dJ(n, x):
        Jm = J_miller(n + 2, x)
        return (Jm[n - 1] - Jm[n + 1]) / 2 if n > 0 else -Jm[1]


    def bessel_zeros(n, S):
        """first S positive zeros of J_n: McMahon start, Newton refinement"""
        z = []
        mu = 4 * n * n
        for s in range(1, S + 1):
            b = (s + n / 2 - 0.25) * np.pi
            x = b - (mu - 1) / (8 * b) - 4 * (mu - 1) * (7 * mu - 31) / (3 * (8 * b) ** 3)
            for _ in range(50):
                Jm = J_miller(n + 2, x)
                d = (Jm[n - 1] - Jm[n + 1]) / 2 if n > 0 else -Jm[1]
                dx = Jm[n] / d; x -= dx
                if abs(dx) < 1e-15 * x: break
            z.append(x)
        return np.array(z)


    def partA():
        print("=" * 78)
        print("PART A  Bessel functions of the first kind J_n(x)")
        print("=" * 78)
        print("J_n(x): series / Miller / mpmath")
        print(f"{'n':>3} {'x':>6} {'Miller':>24} {'mpmath':>24} {'rel.err Miller':>15} {'rel.err series':>15}")
        for n, x in ((0, 1.0), (5, 10.0), (0, 30.0), (3, 50.0), (20, 5.0), (50, 1.0)):
            ref = float(mp.besselj(n, x))
            jm = J(n, x); js = J_series(n, x)
            print(f"{n:3d} {x:6.1f} {jm:24.15e} {ref:24.15e} {abs(jm-ref)/abs(ref):15.2e} {abs(js-ref)/abs(ref):15.2e}")
        # forward recurrence instability at x = 1
        x = 1.0
        Jm = J_miller(30, x)
        Jf = J_forward(30, x, Jm[0], Jm[1])
        ref = np.array([float(mp.besselj(n, x)) for n in range(31)])
        print("\nForward vs backward recurrence at x = 1 (relative error):")
        for n in (2, 5, 10, 15, 20, 25, 30):
            print(f"  n={n:2d}: forward {abs(Jf[n]-ref[n])/abs(ref[n]):9.2e}   Miller {abs(Jm[n]-ref[n])/abs(ref[n]):9.2e}   J_n = {ref[n]:.3e}")
        # Jacobi-Anger identity check
        for x in (0.5, 7.3, 25.0):
            Jm = J_miller(80, x)
            s = Jm[0] + 2 * sum((-1) ** k * Jm[2 * k] for k in range(1, 40))
            print(f"  Jacobi-Anger x={x:5.1f}: J0 - 2J2 + 2J4 - ... - cos x = {s-np.cos(x):.1e}")
        xs = np.linspace(0.1, 40, 50)
        print(f"  max |J_miller - scipy jv| for n<=10, 0.1<x<40: "
              f"{max(np.max(abs(J_miller(10, x) - jv(np.arange(11), x))) for x in xs):.1e}")
        z = {n: bessel_zeros(n, 5) for n in range(4)}
        for n in range(4):
            refz = [float(mp.besseljzero(n, s)) for s in range(1, 6)]
            print(f"  zeros J_{n}: " + ", ".join(f"{v:.12f}" for v in z[n]) + f"   max err {max(abs(z[n]-refz)):.1e}")

        # error-analysis data
        xx = np.linspace(0.5, 60, 240)
        ref0 = np.array([float(mp.besselj(0, x)) for x in xx])
        e_ser = [abs(J_series(0, x) - r) for x, r in zip(xx, ref0)]
        e_mil = [abs(J(0, x) - r) for x, r in zip(xx, ref0)]
        Ms = np.arange(2, 62, 2)
        x = 10.0; r5 = float(mp.besselj(5, x))
        e_M = [abs(J_miller(5, x, M=M)[5] - r5) / abs(r5) if M > 5 else np.nan for M in Ms]
        Ks = np.arange(2, 41, 1)
        e_K = [abs(J_trapezoid(5, x, K) - r5) / abs(r5) + 1e-18 for K in Ks]
        nn = np.arange(31)
        e_f = abs(Jf - ref) / abs(ref); e_b = abs(J_miller(30, 1.0) - ref) / abs(ref)
        print("\nMiller start index M (x=10, n=5): " + "  ".join(f"M={M}:{e:.1e}" for M, e in zip(Ms, e_M) if M in (10, 16, 20, 26, 30, 40)))
        print("Trapezoid panels K (x=10, n=5):   " + "  ".join(f"K={K}:{e:.1e}" for K, e in zip(Ks, e_K) if K in (5, 10, 15, 20, 25, 30)))

        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        xg = np.linspace(0.001, 20, 600)
        for n in range(4):
            ax[0].plot(xg, [J(n, v) for v in xg], color=C[n], lw=2, label=f"$J_{n}$")
            ax[0].plot(z[n][:3], 0 * z[n][:3], "o", ms=4, color=C[n])
        ax[0].axhline(0, color="#888888", lw=.8)
        ax[0].set(xlabel="x", title=r"(a) $J_n(x)$ and its first zeros $j_{n,s}$")
        ax[0].legend(frameon=False, fontsize=8, ncol=4)
        from scipy.special import yv
        for n in range(3):
            ax[1].plot(xg[30:], yv(n, xg[30:]), color=C[n], lw=2, label=f"$Y_{n}$")
        ax[1].set(ylim=(-2, 0.8), xlabel="x", title=r"(b) Second solution $Y_n(x)$ (singular at 0)")
        ax[1].legend(frameon=False, fontsize=8)
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch3_functions.png", dpi=170)

        fig, ax = plt.subplots(1, 3, figsize=(13, 3.7))
        ax[0].semilogy(xx, np.array(e_ser) + 1e-18, color=C[1], lw=1.5, label="power series")
        ax[0].semilogy(xx, np.array(e_mil) + 1e-18, color=C[0], lw=1.5, label="Miller")
        ax[0].set(xlabel="x", ylabel="absolute error", title=r"(a) $J_0(x)$: series cancellation")
        ax[0].legend(frameon=False, fontsize=8)
        ax[1].semilogy(nn[1:], e_f[1:] + 1e-18, "s-", color=C[1], lw=1.5, ms=4, label="forward recurrence")
        ax[1].semilogy(nn[1:], e_b[1:] + 1e-18, "o-", color=C[0], lw=1.5, ms=4, label="backward (Miller)")
        ax[1].set(xlabel="order n", ylabel="relative error", title="(b) Recurrence direction, x = 1")
        ax[1].legend(frameon=False, fontsize=8)
        ax[2].semilogy(Ms, e_M, "o-", color=C[0], lw=1.5, ms=4, label="Miller, start index M")
        ax[2].semilogy(Ks, e_K, "s-", color=C[2], lw=1.5, ms=4, label="trapezoid, K panels")
        ax[2].set(xlabel="M or K", ylabel="relative error", title=r"(c) Convergence for $J_5(10)$")
        ax[2].legend(frameon=False, fontsize=8)
        for a_ in ax: style(a_)
        fig.tight_layout(); fig.savefig("ch3_partA_errors.png", dpi=170)
        return z


    # ============================================================ PART B
    def frobenius(r, m, E, nterm=40):
        """u = r^{m+1/2} sum a_k r^{2k},  2k(2k+2m) a_k = -2E a_{k-1}"""
        r = np.asarray(r, float)
        s = np.zeros_like(r); a = 1.0; p = np.ones_like(r)
        for k in range(nterm):
            s += a * p
            a = -2 * E * a / ((2 * k + 2) * (2 * k + 2 + 2 * m)); p = p * r * r
        return r ** (m + 0.5) * s


    def simpson(y, h):
        return h / 3 * (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum())


    def shoot(E, m, N, rs):
        h = 1.0 / N; r = h * np.arange(N + 1)
        k2 = np.zeros(N + 1); k2[1:] = 2 * E - (m * m - 0.25) / r[1:] ** 2
        c = 1 + h * h * k2 / 12
        js = max(1, int(rs / h + 0.5))
        u = np.zeros(N + 1); u[:js + 2] = frobenius(r[:js + 2], m, E)
        for n in range(js + 1, N):
            u[n + 1] = ((12 - 10 * c[n]) * u[n] - c[n - 1] * u[n - 1]) / c[n + 1]
        return u, r


    def eigen(m, s, N, rs=0.125, zeros=None):
        Ex = zeros[m][s - 1] ** 2 / 2
        a, b = Ex * 0.85, Ex * 1.15
        fa = shoot(a, m, N, rs)[0][-1]
        for _ in range(64):
            mid = 0.5 * (a + b); fm = shoot(mid, m, N, rs)[0][-1]
            if np.sign(fm) == np.sign(fa): a, fa = mid, fm
            else: b = mid
        E = 0.5 * (a + b)
        u, r = shoot(E, m, N, rs)
        u /= np.sqrt(simpson(u * u, r[1]))
        j = zeros[m][s - 1]
        ex = np.sqrt(r) * np.array([J(m, j * v) for v in r]) * np.sqrt(2) / abs(J(m + 1, j))
        if np.dot(u, ex) < 0: u = -u
        return E, u, r, ex


    def partB(z):
        print("\n" + "=" * 78)
        print("PART B  Circular infinite well, radius 1:  Numerov in u = sqrt(r) R,  N = 400, r_s = 0.125")
        print("=" * 78)
        # scan, m = 0
        Eg = np.linspace(0.5, 80, 800)
        F = np.array([shoot(E, 0, 400, 0.125)[0][-1] for E in Eg])
        roots = [0.5 * (Eg[i] + Eg[i + 1]) for i in np.where(np.sign(F[:-1]) != np.sign(F[1:]))[0]]
        print("  scan m=0: sign changes of u(1;E) near " + ", ".join(f"{v:.2f}" for v in roots)
              + "   (exact j_{0,s}^2/2 = " + ", ".join(f"{v**2/2:.2f}" for v in z[0][:4]) + ")")
        print(f"\n{'m':>2} {'s':>2} {'E Numerov':>17} {'j^2/2 (Part A)':>17} {'|dE|':>9} {'norm':>15} {'max|u-u_ex|':>12} {'<r^2>':>10} {'exact':>10}")
        store = {}
        for (m, s) in ((0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (2, 1), (3, 1)):
            E, u, r, ex = eigen(m, s, 400, zeros=z)
            Ex = z[m][s - 1] ** 2 / 2
            store[m, s] = (u, r, ex)
            print(f"{m:2d} {s:2d} {E:17.12f} {Ex:17.12f} {abs(E-Ex):9.1e} {simpson(u*u,r[1]):15.12f} {np.max(abs(u-ex)):12.1e} {simpson(u*u*r*r, r[1]):10.6f} {1/3+2*(m*m-1)/(3*z[m][s-1]**2):10.6f}")
        ov = max(abs(simpson(store[0, a][0] * store[0, b][0], 1 / 400)) for a in (1, 2, 3) for b in (1, 2, 3) if a < b)
        print(f"  orthogonality (m=0, s=1,2,3): max |<u_s|u_s'>| = {ov:.1e}")

        Ns = np.array([20, 40, 80, 160, 320, 640, 1280])
        hs = 1.0 / Ns
        err = {}
        for m in (0, 1, 2):
            Ex = z[m][0] ** 2 / 2
            for rs, lab in ((0.0, "first nodes"), (0.125, "r_s")):
                err[m, lab] = [abs(eigen(m, 1, N, rs, z)[0] - Ex) for N in Ns]
        print("\nError of E_{m,1} vs h: Frobenius start at first nodes  vs  at fixed r_s = 0.125")
        print(f"{'N':>6} {'h':>9}" + "".join(f" {'m=%d nodes' % m:>12} {'m=%d r_s' % m:>11}" for m in (0, 1, 2)))
        for i, N in enumerate(Ns):
            print(f"{N:6d} {hs[i]:9.6f}" + "".join(f" {err[m,'first nodes'][i]:12.2e} {err[m,'r_s'][i]:11.2e}" for m in (0, 1, 2)))
        for m in (0, 1, 2):
            for lab in ("first nodes", "r_s"):
                e = np.array(err[m, lab]); ok = e > 1e-12
                print(f"  m={m} {lab:12s}: observed order {np.polyfit(np.log(hs[ok][1:6]), np.log(e[ok][1:6]), 1)[0]:.2f}")
        E1 = eigen(0, 1, 160, 0.125, z)[0]; E2 = eigen(0, 1, 320, 0.125, z)[0]
        ER = (16 * E2 - E1) / 15
        print(f"Richardson m=0: E(1/160)={E1:.12f} E(1/320)={E2:.12f} E_R={ER:.12f} err={abs(ER - z[0][0]**2/2):.1e}")

        fig, ax = plt.subplots(1, 2, figsize=(10, 3.9))
        for i, (m, s) in enumerate(((0, 1), (0, 2), (1, 1), (2, 1), (1, 2))):
            u, r, ex = store[m, s]
            R = np.zeros_like(u); R[1:] = u[1:] / np.sqrt(r[1:]); R[0] = R[1] if m == 0 else 0
            ax[0].plot(r, R, color=C[i], lw=2, label=f"m={m}, s={s}")
            ax[0].plot(r[1::16], ex[1::16] / np.sqrt(r[1::16]), "o", ms=2.5, color="#333333")
        ax[0].set(xlabel="r", ylabel="R(r)", title=r"(a) Radial functions (dots: $\sqrt{2}J_m(jr)/|J_{m+1}(j)|$)")
        ax[0].legend(frameon=False, fontsize=7, ncol=2)
        # 2D density of (m=1,s=2) cos(phi) standing wave
        xg = np.linspace(-1, 1, 241); X, Y = np.meshgrid(xg, xg)
        Rr = np.hypot(X, Y); Ph = np.arctan2(Y, X)
        j = z[1][1]
        psi = np.where(Rr <= 1, jv(1, j * Rr) * np.cos(Ph), np.nan)
        im = ax[1].imshow(psi ** 2, extent=(-1, 1, -1, 1), origin="lower", cmap="Blues")
        ax[1].set(title=r"(b) $|\psi|^2$ for m=1, s=2  ($\cos\phi$ standing wave)", xlabel="x", ylabel="y")
        style(ax[0])
        fig.tight_layout(); fig.savefig("ch3_well.png", dpi=170)

        fig, ax = plt.subplots(figsize=(6.6, 4.2))
        for i, m in enumerate((0, 1, 2)):
            ax.loglog(hs, err[m, "first nodes"], "s--", color=C[i], lw=1.5, ms=5, label=f"m={m}: start at first nodes")
            ax.loglog(hs, err[m, "r_s"], "o-", color=C[i], lw=2, ms=5, label=fr"m={m}: Frobenius start at $r_s$=1/8")
        ax.loglog(hs, err[0, "r_s"][0] * (hs / hs[0]) ** 4, ":", color="#888888", label=r"$\propto h^4$")
        ax.loglog(hs, err[1, "first nodes"][0] * (hs / hs[0]) ** 2, "-.", color="#888888", label=r"$\propto h^2$")
        ax.set(xlabel="h = 1/N", ylabel=r"$|E_{m,1}-j_{m,1}^2/2|$", title="Circular well: the start fault (order $\\min(4,2m)$)\nand its cure")
        ax.legend(frameon=False, fontsize=7); style(ax)
        fig.tight_layout(); fig.savefig("ch3_convergence.png", dpi=170)


    if __name__ == "__main__":
        z = partA(); partB(z)

## 3.6 Fortran 2008 code

File: `ch3_bessel_circular.f90`

    !=======================================================================
    ! Chapter 3 -- BESSEL FUNCTIONS J_n and the CIRCULAR INFINITE WELL (F2008)
    ! Part A: J_n(x) by Miller's backward recurrence (normalised with
    !         J0 + 2 sum J_2k = 1), forward recurrence, power series,
    !         zeros by McMahon + Newton; independent check with the Fortran
    !         2008 intrinsic bessel_jn and the Jacobi-Anger identity
    ! Part B: u = sqrt(r) R,  u'' + [2E - (m^2-1/4)/r^2] u = 0,  u(1) = 0
    !         Numerov outward shooting + bisection, Frobenius start
    ! Output: screen tables + ch3_f_conv.dat
    ! Compile: gfortran -O2 -o ch3 ch3_bessel_circular.f90 && ./ch3
    !=======================================================================
    module bessel_mod
      implicit none
      integer,  parameter :: dp = kind(1.0d0)
      real(dp), parameter :: pi = 3.141592653589793238_dp
    contains
      ! J_0..J_nmax(x), x > 0, Miller backward recurrence from even index M
      subroutine j_miller(nmax, x, Jv, Mstart)
        integer,  intent(in)  :: nmax
        real(dp), intent(in)  :: x
        real(dp), intent(out) :: Jv(0:nmax)
        integer,  intent(in), optional :: Mstart
        real(dp), allocatable :: f(:)
        real(dp) :: nrm
        integer  :: M, k
        if (present(Mstart)) then
           M = Mstart
        else
           M = 2*((max(nmax, int(x)) + int(sqrt(64.0_dp*max(nmax, int(x), 1))) + 10)/2)
        end if
        M = M + mod(M, 2)
        allocate(f(0:M+1))
        f = 0.0_dp; f(M) = 1.0d-30
        do k = M, 1, -1
           f(k-1) = 2*k/x*f(k) - f(k+1)
           if (abs(f(k-1)) > 1.0d250) f(k-1:M+1) = f(k-1:M+1)*1.0d-250
        end do
        nrm = f(0) + 2*sum(f(2:M:2))
        Jv = 0.0_dp
        Jv(0:min(nmax, M)) = f(0:min(nmax, M))/nrm
      end subroutine j_miller

      real(dp) function J(n, x)
        integer,  intent(in) :: n
        real(dp), intent(in) :: x
        real(dp) :: Jv(0:n+1)
        if (x == 0.0_dp) then
           J = merge(1.0_dp, 0.0_dp, n == 0); return
        end if
        call j_miller(n+1, x, Jv); J = Jv(n)
      end function J

      real(dp) function j_series(n, x)
        integer,  intent(in) :: n
        real(dp), intent(in) :: x
        real(dp) :: term
        integer  :: k
        term = (x/2)**n/gamma(n + 1.0_dp); j_series = 0.0_dp
        do k = 0, 300
           j_series = j_series + term
           term = -term*(x/2)**2/((k + 1)*(k + 1 + n))
           if (abs(term) < 1.0d-17*abs(j_series) .and. k > x) exit
        end do
      end function j_series

      subroutine bessel_zeros(n, S, z)
        integer,  intent(in)  :: n, S
        real(dp), intent(out) :: z(S)
        real(dp) :: bb, mu, x, dx, Jv(0:n+2), d
        integer  :: k, it
        mu = 4.0_dp*n*n
        do k = 1, S
           bb = (k + n/2.0_dp - 0.25_dp)*pi
           x = bb - (mu - 1)/(8*bb) - 4*(mu - 1)*(7*mu - 31)/(3*(8*bb)**3)
           do it = 1, 50
              call j_miller(n+2, x, Jv)
              if (n > 0) then
                 d = (Jv(n-1) - Jv(n+1))/2
              else
                 d = -Jv(1)
              end if
              dx = Jv(n)/d; x = x - dx
              if (abs(dx) < 1.0d-15*x) exit
           end do
           z(k) = x
        end do
      end subroutine bessel_zeros
    end module bessel_mod

    module well_mod
      use bessel_mod
      implicit none
    contains
      real(dp) function frob(r, m, E)
        real(dp), intent(in) :: r, E
        integer,  intent(in) :: m
        real(dp) :: a, s, p
        integer  :: k
        s = 0.0_dp; a = 1.0_dp; p = 1.0_dp
        do k = 0, 39
           s = s + a*p
           a = -2*E*a/((2*k + 2)*(2*k + 2 + 2*m)); p = p*r*r
        end do
        frob = r**(m + 0.5_dp)*s
      end function frob

      real(dp) function simpson(y, h, n)
        integer,  intent(in) :: n
        real(dp), intent(in) :: y(0:n), h
        simpson = h/3*(y(0) + y(n) + 4*sum(y(1:n-1:2)) + 2*sum(y(2:n-2:2)))
      end function simpson

      subroutine shoot(E, m, N, rs, u)
        real(dp), intent(in)  :: E, rs
        integer,  intent(in)  :: m, N
        real(dp), intent(out) :: u(0:N)
        real(dp) :: h, r(0:N), c(0:N)
        integer  :: j, js
        h = 1.0_dp/N; r = [(j*h, j=0,N)]
        c(0) = 1.0_dp; c(1:N) = 1 + h*h*(2*E - (m*m - 0.25_dp)/r(1:N)**2)/12
        js = max(1, nint(rs/h))
        u = 0.0_dp
        do j = 0, js+1
           u(j) = frob(r(j), m, E)
        end do
        do j = js+1, N-1
           u(j+1) = ((12 - 10*c(j))*u(j) - c(j-1)*u(j-1))/c(j+1)
        end do
      end subroutine shoot

      subroutine eigen(m, Ex, N, rs, E, u)
        integer,  intent(in)  :: m, N
        real(dp), intent(in)  :: Ex, rs
        real(dp), intent(out) :: E, u(0:N)
        real(dp) :: a, b, fa, mid
        integer  :: it
        a = 0.85_dp*Ex; b = 1.15_dp*Ex
        call shoot(a, m, N, rs, u); fa = u(N)
        do it = 1, 64
           mid = 0.5_dp*(a + b)
           call shoot(mid, m, N, rs, u)
           if (sign(1.0_dp, u(N)) == sign(1.0_dp, fa)) then
              a = mid; fa = u(N)
           else
              b = mid
           end if
        end do
        E = 0.5_dp*(a + b)
        call shoot(E, m, N, rs, u)
        u = u/sqrt(simpson(u*u, 1.0_dp/N, N))
      end subroutine eigen
    end module well_mod

    program ch3
      use bessel_mod
      use well_mod
      implicit none
      integer, parameter :: NN = 400
      real(dp) :: Jv(0:80), Jf(0:30), z(0:3,5), x, s, E, u(0:NN), uex(0:NN), r, Eex, e1(7), e2(7), maxd
      real(dp), allocatable :: uu(:)
      integer  :: i, k, m, n, sidx, Ns(7) = [20, 40, 80, 160, 320, 640, 1280]
      real(dp) :: xja(3) = [0.5_dp, 7.3_dp, 25.0_dp]
      integer  :: mlist(7) = [0,0,0,1,1,2,3], slist(7) = [1,2,3,1,2,1,1]

      print '(a)', repeat('=',78)
      print '(a)', 'PART A  Bessel functions J_n (Fortran); reference = intrinsic bessel_jn'
      print '(a)', repeat('=',78)
      maxd = 0.0_dp
      do i = 1, 400
         x = 0.1_dp*i
         call j_miller(10, x, Jv(0:10))
         do n = 0, 10
            maxd = max(maxd, abs(Jv(n) - bessel_jn(n, x)))
         end do
      end do
      print '(a,es9.2)', ' max |J_miller - bessel_jn| for n<=10, 0.1<=x<=40: ', maxd
      print '(a)', ' power series vs Miller (relative difference):'
      print '(a,2es24.15,es10.2)', '   J_0(30): ', j_series(0, 30.0_dp), J(0, 30.0_dp), abs(j_series(0,30.0_dp)/J(0,30.0_dp)-1)
      print '(a,2es24.15,es10.2)', '   J_3(50): ', j_series(3, 50.0_dp), J(3, 50.0_dp), abs(j_series(3,50.0_dp)/J(3,50.0_dp)-1)
      call j_miller(30, 1.0_dp, Jv(0:30))
      Jf(0) = Jv(0); Jf(1) = Jv(1)
      do n = 1, 29
         Jf(n+1) = 2*n/1.0_dp*Jf(n) - Jf(n-1)
      end do
      print '(a)', ' forward recurrence at x = 1, relative error vs Miller:'
      do n = 5, 30, 5
         print '(a,i3,a,es10.2,a,es10.2)', '   n=', n, '  forward ', abs(Jf(n)/Jv(n) - 1), &
              '   Miller vs bessel_jn ', abs(Jv(n)/bessel_jn(n, 1.0_dp) - 1)
      end do
      do k = 1, 3
         x = xja(k)
         call j_miller(80, x, Jv)
         s = Jv(0)
         do i = 1, 40
            s = s + 2*(-1)**i*Jv(2*i)
         end do
         print '(a,f5.1,a,es9.1)', ' Jacobi-Anger x=', x, ':  J0 - 2J2 + 2J4 - ... - cos x = ', s - cos(x)
      end do
      do m = 0, 3
         call bessel_zeros(m, 5, z(m,:))
         print '(a,i1,a,5f16.12)', ' zeros J_', m, ':', z(m,:)
      end do
      print '(a,4es9.1)', ' check |bessel_jn(m, j_m1)|:', (abs(bessel_jn(m, z(m,1))), m=0,3)

      print '(/a)', repeat('=',78)
      print '(a)', 'PART B  Circular infinite well, Numerov, N = 400, r_s = 0.125'
      print '(a)', repeat('=',78)
      print '(a2,a3,a17,a17,a10,a16,a12,a10,a10)', 'm', 's', 'E Numerov', 'j^2/2', '|dE|', 'norm', 'max|u-ue|', '<r^2>', 'exact'
      do k = 1, 7
         m = mlist(k); sidx = slist(k); Eex = z(m,sidx)**2/2
         call eigen(m, Eex, NN, 0.125_dp, E, u)
         do i = 0, NN
            r = i/real(NN,dp)
            uex(i) = sqrt(r)*bessel_jn(m, z(m,sidx)*r)*sqrt(2.0_dp)/abs(bessel_jn(m+1, z(m,sidx)))
         end do
         if (sum(u*uex) < 0) u = -u
         print '(i2,i3,2f17.12,es10.1,f16.12,es12.1,2f10.6)', m, sidx, E, Eex, abs(E - Eex), &
              simpson(u*u, 1.0_dp/NN, NN), maxval(abs(u - uex)), &
              simpson(u*u*[((i/real(NN,dp))**2, i=0,NN)], 1.0_dp/NN, NN), 1/3.0_dp + 2*(m*m - 1)/(3*z(m,sidx)**2)
      end do

      open(10, file='ch3_f_conv.dat', status='replace')
      print '(/a)', 'Error of E_{m,1} vs N: start at first nodes | at r_s = 1/8'
      do m = 0, 2
         Eex = z(m,1)**2/2
         do i = 1, 7
            allocate(uu(0:Ns(i)))
            call eigen(m, Eex, Ns(i), 0.0_dp, E, uu);   e1(i) = abs(E - Eex)
            call eigen(m, Eex, Ns(i), 0.125_dp, E, uu); e2(i) = abs(E - Eex)
            write(10,'(i3,i6,3es16.7)') m, Ns(i), 1.0_dp/Ns(i), e1(i), e2(i)
            deallocate(uu)
         end do
         print '(a,i1,a,7es9.1)', ' m=', m, ' first nodes:', e1
         print '(a,i1,a,7es9.1)', ' m=', m, ' r_s = 1/8  :', e2
      end do
      close(10)
    end program ch3

## 3.7 Results, normalisation and verification

**Part A.**

| **n** | **x** | **Miller** | **rel. error Miller** | **rel. error series** |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0.7651976865579666 | 0 | 0 |
| 5 | 10 | −0.2340615281867937 | 3.6e-16 | 3.9e-14 |
| 0 | 30 | −0.08636798358104024 | 3.2e-16 | 1.4e-04 |
| 3 | 50 | 0.09273480406163438 | 6.0e-16 | 2.9e+04 |
| 20 | 5 | 2.770330052128941e-11 | 3.5e-16 | 2.3e-16 |
| 50 | 1 | 2.906004948173239e-80 | 1.3e-16 | 1.3e-16 |

Forward recurrence at $`x = 1`$ (started from exact $`J_{0},J_{1}`$): relative error $`1.9 \times 10^{- 11}`$ at $`n = 5`$, $`8.2`$ at $`n = 10`$, $`10^{64}`$ at $`n = 30`$; Miller stays at $`4 \times 10^{- 16}`$. Independent checks: Jacobi–Anger identity satisfied to $`4 \times 10^{- 16}`$ for $`x = 0.5,7.3,25`$; agreement with SciPy `jv` ($`5 \times 10^{- 16}`$) and with the Fortran intrinsic `bessel_jn` ($`3 \times 10^{- 16}`$, $`n \leq 10`$, $`0.1 \leq x \leq 40`$). Zeros $`j_{n,s}`$ ($`n \leq 3`$, $`s \leq 5`$) agree with mpmath to $`\leq 2 \times 10^{- 15}`$; e.g. $`j_{0,1} = 2.404825557696`$, $`j_{1,1} = 3.831705970208`$.

**Part B** ($`N = 400`$, $`r_{s} = 1/8`$):

| **m** | **s** | **E Numerov** | **j²/2 (Part A)** | **\|ΔE\|** | **∫u²dr** | **max\|u − u_ex\|** | **⟨r²⟩** | **exact** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 2.891592973150 | 2.891592981473 | 8.3e-09 | 1.000000000000 | 1.7e-09 | 0.218057 | 0.218057 |
| 0 | 2 | 15.235631154365 | 15.235631171831 | 1.7e-08 | 1.000000000000 | 2.2e-09 | 0.311455 | 0.311455 |
| 0 | 3 | 37.443503350309 | 37.443503395348 | 4.5e-08 | 1.000000000000 | 1.9e-09 | 0.324431 | 0.324431 |
| 1 | 1 | 7.340985321312 | 7.340985321062 | 2.5e-10 | 1.000000000000 | 1.2e-10 | 0.333333 | 0.333333 |
| 1 | 2 | 24.609228154294 | 24.609228160847 | 6.6e-09 | 1.000000000000 | 4.3e-10 | 0.333333 | 0.333333 |
| 2 | 1 | 13.187308212838 | 13.187308213582 | 7.4e-10 | 1.000000000000 | 4.9e-11 | 0.409164 | 0.409164 |
| 3 | 1 | 20.353232907800 | 20.353232909100 | 1.3e-09 | 1.000000000000 | 1.8e-10 | 0.464353 | 0.464353 |

Orthogonality of the $`m = 0`$ states: $`7.5 \times 10^{- 10}`$. (Note $`\langle r^{2}\rangle = 1/3`$ exactly for every $`m = 1`$ state — a nice check of the formula.)

<figure>
<img src="docs/special-functions/media/media/image18.png" style="width:5.83333in;height:2.275in" alt="(a) Radial functions R(r) (lines) and the exact \sqrt2 J_m(jr)/|J_{m+1}(j)| (dots). (b) Probability density of the real standing wave J_1(j_{1,2}r)\cos\phi." />
<figcaption><p>(a) Radial functions <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>R</mi><mo stretchy="false" form="prefix">(</mo><mi>r</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">R(r)</annotation></semantics></math> (lines) and the exact <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msqrt><mn>2</mn></msqrt><msub><mi>J</mi><mi>m</mi></msub><mo stretchy="false" form="prefix">(</mo><mi>j</mi><mi>r</mi><mo stretchy="false" form="postfix">)</mo><mi>/</mi><mrow><mo stretchy="true" form="prefix">|</mo><msub><mi>J</mi><mrow><mi>m</mi><mo>+</mo><mn>1</mn></mrow></msub><mo stretchy="false" form="prefix">(</mo><mi>j</mi><mo stretchy="false" form="postfix">)</mo><mo stretchy="true" form="postfix">|</mo></mrow></mrow><annotation encoding="application/x-tex">\sqrt{2}J_{m}(jr)/\left| J_{m + 1}(j) \right|</annotation></semantics></math> (dots). (b) Probability density of the real standing wave <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msub><mi>J</mi><mn>1</mn></msub><mrow><mo stretchy="true" form="prefix">(</mo><msub><mi>j</mi><mrow><mn>1</mn><mo>,</mo><mn>2</mn></mrow></msub><mi>r</mi><mo stretchy="true" form="postfix">)</mo></mrow><mi>c</mi><mi>o</mi><mi>s</mi><mi>ϕ</mi></mrow><annotation encoding="application/x-tex">J_{1}\left( j_{1,2}r \right)cos\phi</annotation></semantics></math>.</p></figcaption>
</figure>

## 3.8 Error analysis and convergence

<figure>
<img src="docs/special-functions/media/media/image19.png" style="width:5.83333in;height:1.66026in" alt="(a) The power series for J_0 loses accuracy like e^x. (b) Forward recurrence explodes for n &gt; x; Miller’s backward recurrence does not. (c) Convergence of Miller’s algorithm with the start index M and of the trapezoid rule with the number of panels K for J_5(10): both geometric; the trapezoid rule reaches machine precision with K\approx20." />
<figcaption><p>(a) The power series for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>J</mi><mn>0</mn></msub><annotation encoding="application/x-tex">J_{0}</annotation></semantics></math> loses accuracy like <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msup><mi>e</mi><mi>x</mi></msup><annotation encoding="application/x-tex">e^{x}</annotation></semantics></math>. (b) Forward recurrence explodes for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>n</mi><mo>&gt;</mo><mi>x</mi></mrow><annotation encoding="application/x-tex">n &gt; x</annotation></semantics></math>; Miller’s backward recurrence does not. (c) Convergence of Miller’s algorithm with the start index <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mi>M</mi><annotation encoding="application/x-tex">M</annotation></semantics></math> and of the trapezoid rule with the number of panels <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mi>K</mi><annotation encoding="application/x-tex">K</annotation></semantics></math> for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msub><mi>J</mi><mn>5</mn></msub><mo stretchy="false" form="prefix">(</mo><mn>10</mn><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">J_{5}(10)</annotation></semantics></math>: both geometric; the trapezoid rule reaches machine precision with <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>K</mi><mo>≈</mo><mn>20</mn></mrow><annotation encoding="application/x-tex">K \approx 20</annotation></semantics></math>.</p></figcaption>
</figure>

| **N** | **m=0 first nodes** | **m=0 r_s=1/8** | **m=1 first nodes** | **m=1 r_s=1/8** | **m=2 first nodes** | **m=2 r_s=1/8** |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 1.25e-02 | 3.51e-04 | 2.34e-04 | 4.42e-07 | 1.22e-04 | 1.17e-04 |
| 40 | 1.27e-02 | 5.90e-05 | 6.85e-05 | 1.71e-06 | 7.99e-06 | 7.35e-06 |
| 80 | 1.28e-02 | 4.44e-06 | 1.79e-05 | 1.33e-07 | 5.23e-07 | 4.60e-07 |
| 160 | 1.29e-02 | 3.06e-07 | 4.51e-06 | 9.23e-09 | 3.41e-08 | 2.88e-08 |
| 320 | 1.29e-02 | 2.01e-08 | 1.13e-06 | 6.07e-10 | 2.22e-09 | 1.81e-09 |
| 640 | 1.29e-02 | 1.27e-09 | 2.83e-07 | 4.25e-11 | 1.31e-10 | 1.02e-10 |
| 1280 | 1.30e-02 | 7.57e-11 | 7.08e-08 | 2.19e-12 | 1.08e-11 | 1.08e-11 |
| **order** | **0.0** | **3.9** | **2.0** | **3.8** | **4.0** | **4.0** |

<figure>
<img src="docs/special-functions/media/media/image20.png" style="width:4.2in;height:2.67273in" alt="The start fault for the circular well: identical behaviour to the angular equation (order \min(4,2m)), cured by the Frobenius start at a fixed radius." />
<figcaption aria-hidden="true"><p>The start fault for the circular well: identical behaviour to the angular equation (order <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mrow><mi mathvariant="normal">min</mi><mo>&#8289;</mo></mrow><mo stretchy="false" form="prefix">(</mo><mn>4</mn><mo>,</mo><mn>2</mn><mi>m</mi><mo stretchy="false" form="postfix">)</mo></mrow><annotation encoding="application/x-tex">\min(4,2m)</annotation></semantics></math>), cured by the Frobenius start at a fixed radius.</p></figcaption>
</figure>

At $`N = 20`$ the $`m = 1`$ entry with $`r_{s} = 1/8`$ ($`4.4 \times 10^{- 7}`$) is accidentally small (errors of opposite sign cancel); the asymptotic $`h^{4}`$ behaviour starts at $`N = 40`$. **Richardson** ($`m = 0`$): $`E(1/160) = 2.891592675486`$, $`E(1/320) = 2.891592961368`$, $`E_{R} = 2.891592980427`$, error $`1.0 \times 10^{- 9}`$ — a factor 20 better than the finer grid.

## 3.9 Exercises

1.  **McMahon’s expansion.** Compare the one-term ($`\beta`$) and two-term approximations with the exact zeros of $`J_{0}`$ for $`s = 1,5,20`$. *Answer:* one-term errors $`4.9 \times 10^{- 2}`$, $`8.4 \times 10^{- 3}`$, $`2.0 \times 10^{- 3}`$; two-term errors $`4.4 \times 10^{- 3}`$, $`2.4 \times 10^{- 5}`$, $`3.4 \times 10^{- 7}`$ — an asymptotic expansion in $`1/\beta`$.
2.  **Miller’s starting index.** Find empirically the smallest $`M`$ that gives $`J_{5}(10)`$ to $`10^{- 13}`$, and compare with the Numerical-Recipes rule $`M \approx 2\left\lbrack \left( n + \sqrt{40n} \right)/2 \right\rbrack`$ (Press et al. 2007, §6.5). *Answer from the plot:* $`M \approx 30`$.
3.  **Annular well** $`0.5 < r < 1`$ (both walls hard), $`m = 0`$. Show that the eigenvalue condition is $`J_{0}(ka)Y_{0}(k) - J_{0}(k)Y_{0}(ka) = 0`$, and that for a thin annulus $`k_{1} \approx \pi/(1 - a)`$. Then solve it with Numerov — no special start is needed, since $`r = 0`$ is excluded. *Answer:* $`k_{1} = 6.246061839`$, $`E = 19.5066442`$ (thin-annulus estimate $`k = 6.283`$).
4.  **Fault theory.** For $`m = 1`$, show that the ratio of the regular to the irregular solution at $`r = h`$ is $`h^{2}`$, and explain the observed order 2.
5.  **Degeneracies.** List the first ten levels of the circular well with their degeneracy (1 for $`m = 0`$, 2 otherwise) and compare with the spectrum of a square box of the same area.
