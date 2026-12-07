# Physics and analytical solution

For $V(x)=0$ the Schrödinger equation is $\psi'' = -k^2\psi$ with $k = \sqrt{2E}$. Its general solution is

$$
\psi(x) = A e^{ikx} + B e^{-ikx} = C \sin kx + D\cos kx, \qquad E = \frac{k^2}{2}.
$$

Two separate questions are studied.

**Part A — the unbounded free particle (initial-value problem).** With $\psi(0)=0$ and a chosen $k$ the exact solution is $\psi(x) = \sin kx$ (amplitude fixed to 1). Such a state is **not normalisable** on the whole real line: $\int_{-\infty}^{\infty}|\psi|^2dx = \infty$. Continuum states are normalised either to a delta function, $\langle k|k'\rangle = \delta(k-k')$, or by confining the particle to a large box [6, §1.6; 5, §2.4]. Part A therefore tests only the *accuracy* of the integration.

**Part B — free particle in a box $[0,L]$ (eigenvalue problem).** Imposing $\psi(0)=\psi(L)=0$ (infinite walls) quantises $k$ [5, §2.2]:

$$
k_n = \frac{n\pi}{L},\qquad E_n = \frac{n^2\pi^2}{2L^2},\qquad \psi_n(x) = \sqrt{\frac{2}{L}}\,\sin\frac{n\pi x}{L},\qquad n = 1,2,3,\dots
$$

These functions are normalised, $\int_0^L\psi_n^2dx = 1$, and orthogonal. We use $L=1$, so $E_1 = \pi^2/2 = 4.934802200545\ldots$
