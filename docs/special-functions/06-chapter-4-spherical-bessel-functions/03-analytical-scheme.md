# 4.3 Analytical scheme

**Part A.**

1. Upward recurrence from the closed forms — **stable for $y_l$**, **unstable for $j_l$ when $l > x$** ($j_l$ is minimal [17; 18, ch. 4]).
2. **Miller's algorithm for $j_l$** [19; 29, §6.7]: start at $M = l + x + 20 + \sqrt{40(l+x)}$, recur downwards, normalise with $j_0 = \sin x/x$ (or with $j_1$ where $j_0$ is near a zero).
3. For $x<10^{-3}$: the series — the closed forms suffer catastrophic cancellation (e.g. $j_3$ is a difference of terms of size $x^{-4}$ whose result is $x^3/105$).
4. Zeros: scan with step 0.1, then Newton.

**Part B.** Numerov for $u = rR$ with Frobenius series $u = r^{l+1}\sum a_kr^{2k}$, $2k(2k+2l+1)a_k = -2Ea_{k-1}$, evaluated at the first nodes (here $u$ is analytic, so this is sufficient), compared with the naive start $u_1 = h^{l+1}$; outward shooting and bisection as in Chapter 3.
