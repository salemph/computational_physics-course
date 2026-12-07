---
title: "Special Functions of Mathematical Physics — Worked Solutions of the Exercises"
subtitle: "Derivation, result and a self-contained program for every exercise of Chapters 1–4"
---

# How the solutions are organised

Each solution gives the derivation, the numerical answer and the program that produced it. Every program (`chN_exK.py` in `vol2_special_functions/exercises/`) is self-contained and can be run on the page; its recorded output is shown under it. Units $\hbar = m = 1$ (atomic units for hydrogen). Equation and section numbers refer to the course notes.

# Chapter 1 — Laguerre polynomials and the hydrogen atom

## S1.1 — Exactness of Gauss–Laguerre quadrature

Let $p$ be a polynomial of degree $\le 2n-1$. Divide by $L_n$: $p = q\,L_n + r$ with $\deg q,\deg r \le n-1$. Then $\int_0^\infty e^{-x}q L_n\,dx = 0$ by orthogonality ($L_n$ is orthogonal to every polynomial of lower degree), and $\sum_i w_i q(x_i)L_n(x_i) = 0$ because the nodes are the zeros of $L_n$. What remains, $\int e^{-x} r\,dx = \sum_i w_i r(x_i)$, holds because an $n$-point interpolatory rule is exact for degree $n-1$. So the rule is exact for $x^k e^{-x}$, $k \le 2n-1$. For $f = x^{2n}$ the error term $\frac{(n!)^2}{(2n)!}f^{(2n)}$ equals $(n!)^2$ exactly, so the relative error for $k = 2n$ is $(n!)^2/(2n)! = 1/\binom{2n}{n}$. For $n = 20$: $k = 39$ gives $3.7\times10^{-16}$ (round-off), $k = 40$ gives $1/\binom{40}{20} = 7.3\times10^{-12}$ — exactly the value computed.

{{CODE:python:../exercises/ch1_ex1.py}}

## S1.2 — Cancellation in the explicit sum

The terms of $L_{30}^{(1)}(x)$ are $t_k = (-1)^k\binom{31}{30-k}x^k/k!$, with ratio $|t_{k+1}/t_k| = x(30-k)/[(k+1)(k+2)]$. They grow while this ratio exceeds 1; for $x = 60$ that is up to $k = 22$, where $|t_{22}| = 9.2\times10^{24}$, while $|L_{30}^{(1)}(60)| = 4.65\times10^{11}$: thirteen digits cancel. Each term is computed through $\exp(\ln\Gamma\ldots)$ with a relative error of a few tens of $\epsilon$ (proportional to the size of the exponent), so the error of the sum is $\sim 50\,\epsilon\times 9\times10^{24}/4.7\times10^{11} \approx 0.2$. Observed: $0.23$. The three-term recurrence, by contrast, stays at round-off level for every $x$ ($L_n$ is the dominant solution of its recurrence).

{{CODE:python:../exercises/ch1_ex2.py}}

## S1.3 — $\langle r^2\rangle$ of the 3d state

The exact value is $\frac{n^2}{2Z^2}[5n^2+1-3l(l+1)] = \frac{9}{2}(45+1-18) = 126$. Numerov ($h = 0.01$, Frobenius start, two-sided shooting) gives $E = -0.0555555555556$ ($|\Delta E| = 2\times10^{-13}$), and $\langle r^2\rangle = \int_0^R u^2r^2\,dr = 125.999999999$ by Simpson's rule (relative error $8\times10^{-12}$); also $\langle r\rangle = 10.5 = [3n^2-l(l+1)]/2$.

{{CODE:python:../exercises/ch1_ex3.py}}

## S1.4 — Hydrogen-like ions

With $V = -Z/r$ the radial equation is $u'' = [l(l+1)/r^2 - 2Z/r - 2E]u$. Substituting $r = \rho/Z$ gives $Z^2\{u_{\rho\rho} - [l(l+1)/\rho^2 - 2/\rho - 2E/Z^2]u\} = 0$: the hydrogen equation with energy $E/Z^2$. Hence $E_n = -Z^2/(2n^2)$ and every length scales as $1/Z$. In the code, $2/r\to 2Z/r$ in $k^2$, $a_1 = -2Z/(2l+2)$ and $k(k+2l+1)a_k = -2Za_{k-1} - 2Ea_{k-2}$ in the Frobenius series, and $2/n\to 2Z/n$ in $R_{nl}$. Because the box, the step and the start radius can all be taken $Z$ times smaller, the same number of grid points gives the same relative accuracy. For He$^+$ ($Z = 2$, $h = 0.005$, $R = 20n$): $E_1 = -2.00000000037$, and $|\Delta E| \le 6\times10^{-12}$ for $n = 2, 3$ and all $l$.

{{CODE:python:../exercises/ch1_ex4.py}}

## S1.5 — Screened Coulomb (Yukawa) potential

Near the origin $V = -e^{-r/D}/r = -\frac1r + \frac1D - \frac{r}{2D^2} + \dots$: a Coulomb potential raised by $1/D$, so $k^2 = 2(E - 1/D) + 2/r + \dots$ and the Coulomb Frobenius series at the shifted energy $E\to E - 1/D$ is a natural first start. It gives $E(0.02) = -0.40704107$, $E(0.01) = -0.40704420$, $E(0.005) = -0.40704468$ and the Richardson value $-0.40704441$: converged in $h$, but $1.4\times10^{-5}$ too high. The neglected $r/(2D^2)$ term makes the starting values slightly wrong at the fixed $r_s$; this start error does not depend on $h$ (the start fault of Part 0), and Richardson extrapolation cannot remove it. The cure is the exact series of the Yukawa potential: with $e^{-r/D}/r = \sum_j c_j r^{j-1}$, $c_j = (-1/D)^j/j!$, the recurrence is $k(k+2l+1)a_k = -2\sum_{j\ge0}c_ja_{k-1-j} - 2Ea_{k-2}$. Then $E(0.02) = -0.40705803$, $E(0.01) = -0.40705803$: $E_0 = -0.4070580$, in agreement with the tabulated $-0.407058$ [@Rogers70]. (Unscreened: $-0.5$; first-order perturbation theory $-0.5+1/D = -0.4$.)

{{CODE:python:../exercises/ch1_ex5.py}}

## S1.6 — Why the naive start loses order

The Numerov stencil at $n = 1$ needs $c_0u_0 = \lim_{r\to0}(u + \tfrac{h^2}{12}k^2u) = \tfrac{h^2}{12}\lim k^2u$. With $u = r^{l+1}(1 - r/(l+1) + \dots)$: for $l = 0$, $k^2u \approx (2Z/r)\,r \to 2Z$; for $l = 1$, $u = ar^2+\dots$ and $k^2u \approx -\frac{2}{r^2}ar^2 \to -2a$; for $l \ge 2$ the limit is 0. The naive start uses 0 instead. The missing term is $\tfrac{h^2}{12}\cdot 2Z$ against $u_1 \approx h$ for $l = 0$ — a relative defect $\delta = O(h)$ — and $\tfrac{h^2}{12}\cdot 2a$ against $u_1 \approx ah^2$ for $l = 1$ — $\delta = O(1)$. By Part 0 the defect excites the irregular solution with amplitude $\delta\,h^{s_{reg}-s_{irr}} = \delta\,h^{2l+1}$, so the eigenvalue error is $O(h\cdot h) = O(h^2)$ for s states and $O(1\cdot h^3) = O(h^3)$ for p states. Measured orders: 1.98 (1s) and 3.00 (2p) with the naive start, 4.0 for all states with the Frobenius start; for 3d both starts agree (the limit vanishes).

{{CODE:python:../exercises/ch1_ex6.py}}

# Chapter 2 — Legendre functions and the angular equation

## S2.1 — Exactness of Gauss–Legendre quadrature

The proof is that of S1.1 with $P_n$ and weight 1. For $x^{2n}$ the error is $\frac{2^{2n+1}(n!)^4}{(2n+1)[(2n)!]^3}f^{(2n)} = \frac{2^{2n+1}(n!)^4}{(2n+1)[(2n)!]^2}$. With $n = 30$: $x^{58}$ is integrated to $3.5\times10^{-17}$ (round-off). The first non-exact power, $x^{60}$, has the theoretical error $2^{61}(30!)^4/[61\,(60!)^2] = 2.7\times10^{-18}$, below round-off; the failure becomes visible only at $x^{70}$ ($3\times10^{-14}$).

{{CODE:python:../exercises/ch2_ex1.py}}

## S2.2 — Addition theorem

The addition theorem $P_l(\cos\gamma) = \frac{4\pi}{2l+1}\sum_{m=-l}^{l}Y_{lm}^*(\theta',\phi')Y_{lm}(\theta,\phi)$ with the two directions equal ($\gamma = 0$, $P_l(1) = 1$) gives $\sum_m|Y_{lm}(\theta,\phi)|^2 = (2l+1)/4\pi$: the total probability density of an $l$-shell is isotropic (Unsöld's theorem). With $Y_{lm} = \bar P_l^{|m|}(\cos\theta)e^{im\phi}/\sqrt{2\pi}$ from the normalised recurrence: $l = 5$, $\theta = 0.7$: $0.8753521870054249$ against $11/4\pi = 0.8753521870054244$; the identity also holds to $2\times10^{-14}$ for $l = 150$, where the unnormalised recurrence would overflow.

{{CODE:python:../exercises/ch2_ex2.py}}

## S2.3 — Slow convergence for the Runge function

If $f$ is analytic inside the Bernstein ellipse $E_\rho$ (foci $\pm1$, sum of semi-axes $\rho$), the $n$-point Gauss error decays like $\rho^{-2n}$ [@Trefethen08]. $f = 1/(1+25x^2)$ has poles at $z = \pm i/5$; for $z = iy$ the ellipse through $z$ has $\rho = |z + \sqrt{z^2-1}| = y + \sqrt{1+y^2} = 0.2 + \sqrt{1.04} = 1.2198$. Hence error $\approx \rho^{-2n}$: $1.25\times10^{-7}$ at $n = 40$, against the computed $1.29\times10^{-7}$; the ratio error$/\rho^{-2n}$ stays at 1.02–1.03 from $n = 10$ to 80.

{{CODE:python:../exercises/ch2_ex3.py}}

## S2.4 — Rotor in an electric field

(a) In the basis $\bar P_l^0$ the operator $\cos\theta$ couples only $l \leftrightarrow l\pm1$, with $\langle l|\cos\theta|l+1\rangle = (l+1)/\sqrt{(2l+1)(2l+3)}$. First order vanishes by parity; second order: $\lambda_0^{(2)} = -\beta^2|\langle0|\cos\theta|1\rangle|^2/(2-0) = -\beta^2(1/3)/2 = -\beta^2/6$. (b) Diagonalising $H = l(l+1)\delta_{ll'} + \beta\langle l|\cos\theta|l'\rangle$ for $l < 40$: $\lambda_0 = -0.0016656495$ ($\beta = 0.1$; perturbation theory $-0.0016667$) and $\lambda_0 = -0.1576634831$ ($\beta = 1$; perturbation theory $-0.1667$). (c) Numerov from both poles with the Frobenius series of $u'' + [\lambda + \frac14 + \frac{1}{4\sin^2\theta} - \beta\cos\theta]u = 0$: with $u = \theta^{1/2}\sum a_k\theta^{2k}$, $1/\sin^2\theta = \sum b_j\theta^{2j-2}$, $\cos\theta = \sum g_j\theta^{2j}$, $g_j = (-1)^j/(2j)!$:
$$4k^2a_k = -(\lambda+\tfrac14)a_{k-1} - \tfrac14\sum_{j\ge1}b_ja_{k-j} + \beta\sum_{j\ge0}g_ja_{k-1-j}.$$
At the second pole $\cos\theta = -\cos(\pi-\theta)$, so the same series is used with $\beta\to-\beta$. Result: $-0.0016656497$ and $-0.1576634833$ at $N = 800$, agreeing with (b). **The trap:** a series without the $\cos$ term gives $\approx -0.00104$ and $\approx -0.0997$ — about 40 % wrong — and refining $h$ does not reveal it.

{{CODE:python:../exercises/ch2_ex4.py}}

## S2.5 — The $m = 0$ fault

Near $\theta = 0$, $u'' + \frac{1/4-m^2}{\theta^2}u \approx 0$; with $u = \theta^s$ the indicial equation $s(s-1) + \frac14 - m^2 = 0$ gives $s = \frac12\pm m$. For $m = 0$ the root is double, so the second solution is $\theta^{1/2}\ln\theta$. A start at the first grid nodes makes an $h$-independent relative defect $\delta$ (Part 0); the irregular solution is excited with amplitude $\sim\delta\,u_{reg}(h)/u_{irr}(h) = \delta/|\ln h|$, which decreases only logarithmically — in practice not at all. The table ($l = 2$) shows $|\Delta\lambda| = 1.44, 1.63, 1.70, 1.72, 1.73, 1.73\times10^{-2}$ for $N = 20 \dots 640$: converged in $h$ and wrong in the second digit. For $m = 1$ the ratio is $h^{2}$ and the order is 2; the Frobenius start at fixed $\theta_s = 0.4$ gives order 4 for every $m$.

{{CODE:python:../exercises/ch2_ex5.py}}

# Chapter 3 — Cylindrical Bessel functions

## S3.1 — McMahon's expansion

For $J_0$ ($\mu = 0$): $j_{0,s} \approx \beta + \frac{1}{8\beta} - \frac{124}{3(8\beta)^3}$, $\beta = (s-\frac14)\pi$. One-term errors $4.9\times10^{-2}$, $8.4\times10^{-3}$, $2.0\times10^{-3}$ for $s = 1, 5, 20$; two-term $4.4\times10^{-3}$, $2.4\times10^{-5}$, $3.4\times10^{-7}$; three-term $1.8\times10^{-3}$, $3.2\times10^{-7}$, $2.7\times10^{-10}$. Each term gains a factor of order $\beta^{-2}$: an asymptotic expansion in $1/\beta$, excellent for large $s$ and a good Newton start even for $s = 1$.

{{CODE:python:../exercises/ch3_ex1.py}}

## S3.2 — Miller's starting index

Starting at $M$ with $f_{M+1} = 0$, the computed $f_n$ contains a small admixture of $Y_n$ that decays downwards; the relative error of $J_5(10)$ falls from $8\times10^{-1}$ ($M = 8$) to $1.8\times10^{-13}$ ($M = 30$) and $4.2\times10^{-15}$ ($M = 32$). So $M = 32$ is the smallest even start with error $< 10^{-13}$. The Numerical-Recipes rule $M = 2[(n+\sqrt{40n})/2] = 18$ gives only $5.5\times10^{-5}$: it is designed for $x < n$, whereas here $x = 10 > n = 5$, and the start must lie well above $x$ ($M \approx x + \sqrt{40x} + 10 \approx 30$).

{{CODE:python:../exercises/ch3_ex2.py}}

## S3.3 — Annular well

For $a < r < 1$ the general solution is $R = AJ_0(kr) + BY_0(kr)$ ($Y_0$ is allowed because $r = 0$ is excluded). $R(a) = 0$ gives $R \propto J_0(kr)Y_0(ka) - J_0(ka)Y_0(kr)$, and $R(1) = 0$ gives $J_0(ka)Y_0(k) - J_0(k)Y_0(ka) = 0$. For a thin annulus $k$ is large, $J_0(z) \approx \sqrt{2/\pi z}\cos(z-\pi/4)$, $Y_0(z) \approx \sqrt{2/\pi z}\sin(z-\pi/4)$, and the condition becomes $\sin(k(1-a)) = 0$: $k_1 \approx \pi/(1-a) = 6.283$. Exact: $k_1 = 6.246061839$, $E_1 = k_1^2/2 = 19.5066442$. Numerov for $u = \sqrt r R$ ($u'' + [2E + 1/(4r^2)]u = 0$, $u_0 = 0$, $u_1$ arbitrary) converges with order 4 — $|\Delta E| = 2.0\times10^{-5}, 1.3\times10^{-6}, 7.9\times10^{-8}$ for $N = 25, 50, 100$ — without any special start, because the singular point is outside the domain.

{{CODE:python:../exercises/ch3_ex3.py}}

## S3.4 — Fault theory for $m = 1$

For $u = \sqrt rR$ the indicial exponents are $s = \frac12\pm m$: $r^{3/2}$ (regular) and $r^{-1/2}$ (irregular) for $m = 1$. Their ratio at $r = h$ is $h^{2}$. Starting at the first nodes, the stencil defect is $O(1)$ (the solution is not smooth there), so the irregular solution is excited with amplitude $\sim h^2$ and the eigenvalue error is $O(h^2)$. Measured orders 1.94, 1.98, 2.00, 2.00; with the Frobenius start at $r_s = 1/8$ the order is 4 (the $N = 20$ entry, $4.4\times10^{-7}$, is accidentally small).

{{CODE:python:../exercises/ch3_ex4.py}}

## S3.5 — Degeneracies

The first ten levels $E = j_{m,s}^2/2$ of the disc are 2.8916 (0,1), 7.3410 (1,1), 13.1873 (2,1), 15.2356 (0,2), 20.3532 (3,1), 24.6092 (1,2), 28.7915 (4,1), 35.4250 (2,2), 37.4435 (0,3), 38.4695 (5,1), each with $g = 1$ for $m = 0$ and $g = 2$ ($\pm m$) otherwise: 17 states. A square of the same area $\pi$ has $E = \pi(n_x^2+n_y^2)/2$: 3.1416 (1), 7.8540 (2), 12.566 (1), 15.708 (2), 20.420 (2), 26.704 (2), 28.274 (1), 31.416 (2), 39.270 (2), 40.841 (2): also 17 states. The circle's degeneracies come from rotational symmetry; the square's from the exchange $n_x\leftrightarrow n_y$ plus accidental ones ($1^2+7^2 = 5^2+5^2$). Both obey Weyl's law $N(E) \approx \text{Area}\times E/2\pi$ on average.

{{CODE:python:../exercises/ch3_ex5.py}}

# Chapter 4 — Spherical Bessel functions

## S4.1 — Rayleigh's formula

$j_l = (-x)^l\left(\frac1x\frac{d}{dx}\right)^l\frac{\sin x}{x}$ and $y_l = -(-x)^l\left(\frac1x\frac{d}{dx}\right)^l\frac{\cos x}{x}$ give
$$j_2 = \Big(\frac{3}{x^3}-\frac1x\Big)\sin x - \frac{3}{x^2}\cos x,\qquad y_2 = -\Big(\frac{3}{x^3}-\frac1x\Big)\cos x - \frac{3}{x^2}\sin x,$$
and SymPy confirms $j_ly_{l-1} - j_{l-1}y_l = x^{-2}$ for $l = 1, 2, 3$ (and that $j_2$, $y_2$ agree with its own spherical Bessel functions).

{{CODE:python:../exercises/ch4_ex1.py}}

## S4.2 — Where the upward recurrence fails

$j_l$ and $y_l$ satisfy the same recurrence. A round-off error of relative size $u$ (unit round-off, $1.1\times10^{-16}$) made at the start is a combination of both solutions; the $y_l$ part grows relative to $j_l$ by $|y_l/j_l|$. Hence the relative error of upward $j_l$ is $\approx u\,|y_l(x)/j_l(x)|$, small while $l < x$ and growing explosively once $l > x$ ($j_l$ is minimal, $y_l$ dominant). For $l = 10$, $x = 2$: $|y_{10}/j_{10}| = 5.2\times10^{12}$, prediction $5.8\times10^{-4}$, observed $1.8\times10^{-4}$; for $l = 20$ the upward result is wrong by $10^{20}$. At $x = 10$ the error stays below $10^{-12}$ up to $l = 15$.

{{CODE:python:../exercises/ch4_ex2.py}}

## S4.3 — Finite spherical well (deuteron model)

For $l = 0$ and $E<0$: inside ($r<1$) $u = A\sin qr$, $q = \sqrt{2(V_0-|E|)}$; outside $u = Be^{-\kappa r}$, $\kappa = \sqrt{2|E|}$. Continuity of $u'/u$ at $r = 1$: $q\cot q = -\kappa$. A bound state needs $q_{\max} = \sqrt{2V_0} = 6.32$ to exceed $\pi/2$ (one state) or $3\pi/2 = 4.71$ (two); $5\pi/2 = 7.85$ is not reached: two bound states, $E = -16.3537992$ and $-5.9978397$. Numerov with the edge $r = 1$ on a node: with the naive value $V(1) = -V_0/2$ the error falls as $h^2$ ($5.9\times10^{-4}$ at $h = 0.01$); with the one-sided potential in the neighbouring stencils and the jump term $-\frac{h^3}{12}[k^2]u'$ at the edge (first course, Problem 2) it falls as $h^4$ ($2.7\times10^{-7}$ at $h = 0.01$, $1.1\times10^{-9}$ at $h = 0.0025$).

{{CODE:python:../exercises/ch4_ex3.py}}

## S4.4 — Shell model

Ordering the zeros $z_{l,s}$ of $j_l$: 1s (3.142), 1p (4.493), 1d (5.763), 2s (6.283), 1f (6.988), 2p (7.725), 1g (8.183), 2d (9.095), 1h (9.356), 3s (9.425). With $2(2l+1)$ nucleons per level (spin included) the cumulative occupancies are 2, 8, 18, 20, 34, 40, 58, 68, 90, 92. The large gaps after 2, 8 and 20 reproduce the first three magic numbers; 28, 50, 82 and 126 appear only when the spin–orbit interaction splits each level into $j = l\pm\frac12$ [@Mayer49; @HJS49].

{{CODE:python:../exercises/ch4_ex4.py}}

## S4.5 — Partial-wave check

Take the modulus squared of $e^{ikz} = \sum_l i^l(2l+1)j_l(kr)P_l(\cos\theta)$ and average over $\cos\theta$; with $\frac12\int_{-1}^1P_lP_{l'}\,d\mu = \delta_{ll'}/(2l+1)$: $1 = \sum_l(2l+1)j_l(kr)^2$. Because $j_l(x) \approx x^l/(2l+1)!!$ for $l \gg x$, the terms die out once $l$ exceeds $x$ (the classical impact parameter $l \approx kr$). For $x = 5$ the defect $1-\sum$ is $2.1\times10^{-7}$ at $L = 10$ and $10^{-14}$ at $L = 15$; for $x = 30$ it is $1.3\times10^{-4}$ ($L = 35$), $5.4\times10^{-8}$ ($L = 40$) and round-off at $L = 50$. (Computed with Miller's algorithm; upward recurrence would fail for $l > x$, S4.2.)

{{CODE:python:../exercises/ch4_ex5.py}}

# References

{{BIBLIOGRAPHY}}
