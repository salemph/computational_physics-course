# Physics and analytical solution

$$
V(x) = \begin{cases} V_0, & 0 < x < a\\ 0, & \text{otherwise}\end{cases}\qquad V_0 = 5,\ a = 1 .
$$

A particle of energy $E>0$ arrives from the left. The solution in the three regions is

$$
\psi(x) = \begin{cases}
A e^{ikx} + B e^{-ikx}, & x<0 \quad (\text{incident} + \text{reflected})\\
C e^{\kappa x} + D e^{-\kappa x}, & 0<x<a \quad (E<V_0,\ \kappa=\sqrt{2(V_0-E)})\\
F e^{ikx}, & x>a \quad (\text{transmitted only})
\end{cases}
\qquad k = \sqrt{2E}.
$$

For $E > V_0$ replace $\kappa \to i q$ with $q = \sqrt{2(E-V_0)}$. Continuity of $\psi$ and $\psi'$ at $x=0$ and $x=a$ gives four linear equations; eliminating $B, C, D$ yields the transmission and reflection coefficients [17, ch. 6; 18, ch. III; 5, §2.6]

$$
T = \left|\frac{F}{A}\right|^2 =
\begin{cases}
\left[1 + \dfrac{V_0^2\sinh^2(\kappa a)}{4E(V_0-E)}\right]^{-1}, & E < V_0 \quad\text{(tunnelling)}\\[3ex]
\left[1 + \dfrac{V_0^2\sin^2(q a)}{4E(E-V_0)}\right]^{-1}, & E > V_0
\end{cases}
\qquad R = \left|\frac{B}{A}\right|^2 = 1 - T .
$$

At $E = V_0$ both formulas tend to $T = (1 + V_0 a^2/2)^{-1}$. Above the barrier, **transmission resonances** $T=1$ occur when $qa = n\pi$, i.e. $E = V_0 + n^2\pi^2/2a^2$; the first one is $E = 9.9348$.

**Normalisation of a scattering state.** $\psi$ is not square-integrable, so the normalisation is fixed by the *incident amplitude* ($A=1$) and the meaningful check is conservation of the probability current [17, ch. 6]
$$ j = \frac{1}{2i}\left(\psi^*\psi' - \psi\psi^{*\prime}\right),\qquad j_{\text{inc}} = j_{\text{refl}} + j_{\text{trans}} \;\Longleftrightarrow\; R + T = 1 .$$
