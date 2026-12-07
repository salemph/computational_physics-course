# Physical and geometrical interpretation

* The left-hand side $y_{n+1}-2y_n+y_{n-1}$ measures the **curvature** of $\psi$ on the grid. The Schrödinger equation says that curvature equals $-k^2\psi$: the wavefunction bends *towards* the axis where $E>V$ (oscillation) and *away* from it where $E<V$ (exponential behaviour).
* Plain finite differences evaluate that curvature only at the centre point. Numerov averages it with weights $1:10:1$ — a Simpson-like weighting — so that the leading error term cancels.
* Because the scheme is linear in $y$, the overall scale of the starting values is irrelevant: a wavefunction is defined up to a constant, which is fixed afterwards by **normalisation**.
