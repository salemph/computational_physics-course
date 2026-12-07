# Error of the method

**Local truncation error** [2]. One step commits an error

$$
\tau = -\frac{h^6}{240}\,\psi^{(6)}(x_n) + O(h^8).
$$

**Global error.** The local error is a defect in a *second-difference* equation. Dividing by $h^2$ it acts like a spurious source of size $\tau/h^2 = O(h^4)$ in $\psi''$, which, integrated twice over a fixed interval, produces a global error

$$
\varepsilon_{\text{global}} = O(h^4).
$$

Halving $h$ therefore reduces the error by $2^4 = 16$. The observed ratio 16 is the fingerprint we look for in all convergence tables of this unit.

**Starting-value error.** An error $\delta$ in the second starting value $y_1$ is equivalent to an error $\delta/h$ in the initial slope, which propagates to a global error $O(\delta/h)$. To keep fourth-order accuracy one needs $\delta = O(h^5)$. A first-order Taylor start $y_1 = y_0 + h y'_0$ has $\delta = O(h^3)$ and spoils the method down to $O(h^2)$ — demonstrated numerically in Problem 1.

**Phase (dispersion) error.** For constant $k$ the exact discrete solution of the constant-coefficient recurrence [11, ch. 2] is $e^{\pm i k_h x}$ with

$$
\cos(k_h h) = \frac{1 - \frac{5}{12}(kh)^2}{1 + \frac{1}{12}(kh)^2}
\quad\Longrightarrow\quad
k_h = k\left[1 + \frac{(kh)^4}{480} + \dots\right].
$$

The numerical wave runs slightly faster than the true wave; after a distance $X$ the phase error is $k^5 h^4 X/480$. Rule of thumb: use at least 20–30 grid points per de Broglie wavelength.

**Round-off error** [12; 13, ch. 1–2]. Every step adds an error of order machine precision $\epsilon \approx 10^{-16}$ (IEEE double precision [14]) times $|\psi|$. Accumulated over $N \propto 1/h$ steps of a second-order recursion, the round-off contribution grows roughly like $\epsilon/h^2$. Total error $\approx A h^4 + B\epsilon/h^2$ therefore has a minimum; below an optimal $h$ (here around $h\sim 10^{-3}$) refining the grid makes things *worse*. All convergence plots below show this floor at the level $10^{-11}$–$10^{-12}$.
