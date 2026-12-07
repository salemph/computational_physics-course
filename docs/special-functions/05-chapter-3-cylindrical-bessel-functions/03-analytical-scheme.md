# 3.3 Analytical scheme

**Part A — computing $J_n(x)$.**

1. Power series — accurate for small $x$, but its terms reach $\sim e^{x}/\sqrt{x}$ while the sum is $O(x^{-1/2})$: cancellation for large $x$.
2. Forward recurrence from $J_0, J_1$ — **unstable** for $n > x$ ($J_n$ is minimal [17]).
3. **Miller's algorithm** [19; 20; 18, ch. 4] (recommended): choose even $M > \max(n, x) + \sqrt{64\max(n,x)} + 10$, set $f_{M+1}=0$, $f_M = 10^{-30}$, recur downwards with rescaling, normalise by $f_0 + 2\sum f_{2k}$.
4. Trapezoid rule on the Bessel integral: the integrand is smooth and periodic, so the trapezoid rule converges **geometrically** once the number of panels exceeds $\approx x + n$ [18, ch. 5].
5. Zeros: McMahon start, Newton with $J_n' = (J_{n-1}-J_{n+1})/2$.

**Part B — Numerov.** $u = \sqrt r\,R$:

$$
u'' + \Big[2E - \frac{m^2-\tfrac14}{r^2}\Big]u = 0,\quad u(1)=0,\quad
u = r^{m+1/2}\sum_k a_kr^{2k},\ \ 2k(2k+2m)\,a_k = -2E\,a_{k-1}.
$$

Outward shooting from the Frobenius values on $[0, r_s+h]$ ($r_s = 1/8$, or the first two nodes for comparison) to $r=1$; bisection on the sign of $F(E) = u_N(E)$ in $[0.85, 1.15]\times j_{m,s}^2/2$, with the zeros from Part A.
