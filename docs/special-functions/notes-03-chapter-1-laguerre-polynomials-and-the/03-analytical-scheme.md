# 1.3 Analytical scheme

**Part A — computing $L_n^{(\alpha)}$.**

1. *Recurrence* (stable: $L_n$ is a dominant solution [17; 18, ch. 4]) from $L_0, L_1$.
2. *Explicit sum* — for comparison only: its terms alternate in sign and grow like $x^k/k!$, so for large $x$ the sum suffers catastrophic cancellation.
3. *Gauss–Laguerre nodes*: Newton iteration $z\leftarrow z - L_n/L_n'$ with the Stroud–Secrest initial guesses [21; 29, §4.6]; weights $w_i = \dfrac{\Gamma(n+\alpha+1)\,x_i}{n!\,(n+1)^2\,[L_{n+1}^{(\alpha)}(x_i)]^2}$. Check: Golub–Welsch [22] eigenvalues of the Jacobi matrix with diagonal $2k+1+\alpha$ and off-diagonal $-\sqrt{k(k+\alpha)}$.

**Part B — Numerov for hydrogen.**

* Grid $r_j = jh$, $j = 0..N$, box $R = 40n$ (the tail is $\propto r^n e^{-r/n}$).
* $k_j^2 = 2E + 2/r_j - l(l+1)/r_j^2$, $c_j = 1 + h^2k_j^2/12$.
* **Frobenius start**: $u = r^{l+1}\sum_k a_kr^k$ with $a_0=1$, $a_1 = -2/(2l+2)$,
  $$k(k+2l+1)\,a_k = -2a_{k-1} - 2E\,a_{k-2},$$
  evaluated on all nodes $r_j \le r_s + h$, $r_s = 0.25$. For comparison: the **naive start** $u_0=0$, $u_1=h^{l+1}$.
* **Two-sided shooting** (as for the oscillator of the first course [1; 30, ch. 3]): outward Numerov up to the node $m$ nearest the *outer* classical turning point $r_t = \big[1+\sqrt{1+2El(l+1)}\big]/(-2E)$; inward Numerov from $R$ with $u_N=0$, $u_{N-1}=10^{-30}$.
* Matching function: discrete Wronskian $D(E) = u^L_{m+1}u^R_m - u^L_mu^R_{m+1}$; scan $E$ on a logarithmic grid, refine by bisection (60 halvings).
* Normalise with Simpson; compare with $rR_{nl}$ built from the **Part A recurrence** (so Part A is verified by Part B and vice versa).
