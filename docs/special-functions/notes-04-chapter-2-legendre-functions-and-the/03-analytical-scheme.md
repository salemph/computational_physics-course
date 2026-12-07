# 2.3 Analytical scheme

**Part A.** Bonnet recurrence (stable forwards); explicit sum for comparison; normalised recurrence for $\bar P_l^m$; Gauss–Legendre nodes by Newton [29, §4.6] from Tricomi's guesses [18, ch. 7] $\cos\big(\pi(i-\tfrac14)/(n+\tfrac12)\big)$, weights $w_i = 2/[(1-x_i^2)P_n'(x_i)^2]$.

**Part B.** Liouville transform $u = \sqrt{\sin\theta}\,\Theta$:

$$
u'' + \Big[\lambda + \tfrac14 + \frac{\tfrac14 - m^2}{\sin^2\theta}\Big]u = 0,\qquad u\sim\theta^{m+1/2}\ (\theta\to0),\qquad \int_0^\pi u^2\,d\theta = \int_0^\pi\Theta^2\sin\theta\,d\theta .
$$

* Grid $\theta_j = j\pi/N$, $N$ even; $c_j = 1+h^2k_j^2/12$.
* Frobenius series $u = \theta^{m+1/2}\sum_k a_k\theta^{2k}$ with $1/\sin^2\theta = \sum_j b_j\theta^{2j-2}$ ($b = 1, \tfrac13, \tfrac1{15}, \tfrac2{189}, \tfrac1{675}, \dots$):
  $$2k(2k+2m)\,a_k = -(\lambda+\tfrac14)\,a_{k-1} - (\tfrac14-m^2)\sum_{j\ge1}b_ja_{k-j}.$$
* Two-sided shooting from **both poles** (the problem is symmetric), matched at $\theta = \pi/2$ with the discrete Wronskian $D(\lambda)$; bracket $[l^2-\tfrac12,\ l^2+2l+\tfrac32]$, 64 bisections.
* Start either at the first two nodes or at fixed $\theta_s = 0.4$.
