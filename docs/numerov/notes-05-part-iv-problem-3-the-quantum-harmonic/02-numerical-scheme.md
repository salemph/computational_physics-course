# Numerical scheme

* Grid $x_j = -L + jh$, $h = 2L/N$, on a finite box $[-L, L]$ ($L = 7$ by default); boundary conditions $\psi(\pm L) = 0$, justified because $\psi_n(\pm L)$ is astronomically small.
* **Why not shoot from one side only (fault no. 4)?** Beyond the right turning point the general solution is a mixture of $e^{-x^2/2}$ (physical) and $e^{+x^2/2}$ (unphysical). Any error — round-off or an energy that is wrong by $10^{-6}$ — excites the growing solution, which dominates exponentially. Integrating from $-L$ all the way to $+L$ is therefore extremely ill-conditioned (Figure below, panel a).
* **Two-sided shooting** [3, ch. 3; 10]. Integrate *outward* from $-L$ ($\psi_0 = 0$, $\psi_1 = \eta$) and *inward* from $+L$ ($\psi_N = 0$, $\psi_{N-1} = \eta$). In both directions we integrate from the forbidden region towards the allowed region, so the physically decaying solution is the *growing* one in the direction of integration — a stable process. The two pieces meet at the node $m$ nearest the right turning point.
* **Matching function.** The two pieces must be proportional to each other. Instead of matching logarithmic derivatives (which has poles where $\psi_m = 0$), we use the **discrete Wronskian** (Casoratian) [11, ch. 2]
$$D(E) = \psi^L_{m+1}\psi^R_m - \psi^L_m\psi^R_{m+1}.$$
Because $u_j = c_j\psi_j$ satisfies $u_{j+1} + u_{j-1} = (12/c_j - 10)\,u_j$, the quantity $c_mc_{m+1}D$ is independent of $m$, and $D = 0$ holds **exactly** when the two discrete solutions coincide — i.e. at the eigenvalue of the discrete problem. $D(E)$ is smooth and has no poles, so a scan + bisection is robust.
* After convergence the pieces are glued at $m$, normalised with Simpson, the nodes are counted to identify $n$, and the sign is fixed.

```{figure} /numerov/_img/figures-fig_instability.png
:alt: The instability fault and its cure. (a) Shooting from the left only: an energy error of 10^-6 makes psi explode beyond the turning point. (b) Two-sided shooting at a trial energy t
:width: 100%
:align: center

The instability fault and its cure. (a) Shooting from the left only: an energy error of $10^{-6}$ makes $\psi$ explode beyond the turning point. (b) Two-sided shooting at a trial energy that is not an eigenvalue: the two pieces meet with a kink at the matching node; the kink vanishes when $D(E)=0$.
```
