# Strengths and faults (limitations) of the Numerov method

The method is elegant and accurate, *nevertheless* it has well-defined faults which every user must know [2; 4; 10]. Each of them is met — and cured — in one of the three problems.

| # | Fault / limitation | Consequence | Cure used in this unit |
|--|------------------|------------------|------------------|
| 1 | Only for $y'' = -g y + s$ (no $y'$ term) | Equations with first derivatives must first be transformed (e.g. $R(r)=u(r)/r$ in the radial problem) | All three problems already have this form |
| 2 | Not self-starting: needs $y_0$ **and** $y_1$ | An inaccurate $y_1$ degrades the order from 4 to 2 | Exact or asymptotic start values (Problem 1, Part A) |
| 3 | Assumes a smooth potential: $\psi^{(6)}$ must exist | A step in $V$ (barrier edge) drops the order to 2 | Edge nodes, one-sided $V$, jump correction (Problem 2) |
| 4 | Unstable when integrating **into** a classically forbidden region | Growing exponential $e^{+\kappa x}$ swamps the physical decaying one | Two-sided shooting with matching (Problem 3) |
| 5 | Requires $c_n = 1 + h^2 k_n^2/12 \neq 0$ | For deep forbidden regions with coarse $h$ the scheme breaks down | Choose $h$ so that $h^2 k^2 \gg -12$ (i.e. small in magnitude) |
| 6 | Uniform grid only | Singular or long-range potentials need very many points | (Logarithmic grid + change of variable — not needed here) |
| 7 | It is an *integrator*, not an eigenvalue solver | Energies must be found by shooting + root finding; levels can be missed | Energy scan + bisection + node counting (Problems 1, 3) |
| 8 | Round-off floor | Error stops decreasing for very small $h$ | Use $h$ near the optimum; Richardson extrapolation |
| 9 | Free-particle (continuum) states are not square-integrable | $\int\psi^*\psi\,dx$ diverges | Box normalisation (Problem 1) or flux normalisation (Problem 2) |
