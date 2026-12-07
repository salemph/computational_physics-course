# Numerov near a regular singular point: the Frobenius start and the start fault

Near $r=0$ the solutions of the normal-form equations behave like $r^{s}$, where $s$ solves the indicial equation of the Frobenius method [16, ch. 3; 14, §7.5]:

| Problem | regular solution | irregular solution | $u$ analytic at 0? |
|---|---|---|---|
| hydrogen / spherical well | $r^{l+1}$ | $r^{-l}$ | **yes** |
| circular well (index $m$) | $r^{m+1/2}$ | $r^{-m+1/2}$ (or $r^{1/2}\ln r$ for $m=0$) | **no** |
| polar angle (index $m$) | $\theta^{m+1/2}$ | $\theta^{-m+1/2}$ (log for $m=0$) | **no** |

**Frobenius start.** Inserting $u = r^{s}\sum_k a_k r^k$ into the equation gives a recurrence for the $a_k$; with 25–40 terms the series is accurate to machine precision for small $r$. The series values provide the starting values that Numerov needs (fault no. 2 of the first course [1]).

**The start fault.** A useful way to understand what goes wrong near $r=0$ is the following argument. Suppose that near $r\approx h$ the computation makes a *relative* error $\delta$. Such a local error adds a small multiple of the **irregular** solution to the computed one, with amplitude

$$
\alpha \;\sim\; \delta\;\frac{u_{\text{reg}}(h)}{u_{\text{irr}}(h)} \;=\; \delta\, h^{\,s_{\text{reg}}-s_{\text{irr}}} ,
$$

and the error in the eigenvalue is proportional to $\alpha$. Two mechanisms produce an $h$-independent $\delta$:

1. **Non-analytic solution, start at the first grid nodes.** For $u\propto r^{m+1/2}$, the Numerov stencil centred at node $j$ has a relative defect that depends on $j$ but **not on $h$** (figure below, panel b), because $u^{(6)}\propto r^{m-11/2}$. Hence $\delta=O(1)$ and the eigenvalue error is $O(h^{2m})$: **no convergence for $m=0$, second order for $m=1$, fourth order only for $m\ge 2$.**
2. **Analytic solution, "naive" textbook start** $u_0 = 0,\ u_1 = h^{l+1}$ with $c_0u_0$ taken as $0$. The correct value of $c_0u_0 = \lim_{r\to0}\big(u + \tfrac{h^2}{12}k^2u\big)$ is *not* zero when $k^2u$ has a finite limit at $r=0$ — this happens for the Coulomb term with $l=0$ and for the centrifugal term with $l=1$. The resulting defect gives order $h^{2}$ (hydrogen s states) and $h^{3}$ (p states).

**The cure** is simple: evaluate the Frobenius series on $[0, r_s]$ for a *fixed* $r_s$ (independent of $h$; we use $r_s = 1/8$, $\theta_s = 0.4$ or $r_s = 0.25$) and start Numerov from there. The solution is then smooth on the Numerov interval and fourth order is restored in every case. This "start fault and its cure" is the central numerical lesson of this course; each chapter demonstrates it.

```{figure} /special-functions/_img/figures-fig_start_fault.png
:alt: (a) Regular and irregular solutions for m=0. (b) Relative defect of the Numerov stencil applied to the exact solution near the origin: for sqrt r Jm it does not decrease with h (cu
:width: 100%
:align: center

(a) Regular and irregular solutions for $m=0$. (b) Relative defect of the Numerov stencil applied to the exact solution near the origin: for $\sqrt r J_m$ it does not decrease with $h$ (curves for $h=0.02$ and $0.005$ coincide), for the analytic $r j_1$ it is tiny. (c) The cure: Frobenius series up to a fixed $r_s$, Numerov beyond.
```
