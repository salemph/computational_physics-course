# 5.3 (c) Numerical schemes

-   **Wielandt:** one-group diffusion (Chapter 2 discretisation), Ua material, half-slab of thickness $a$, 400 cells; tridiagonal solve of $\left( A - F/k_{e} \right)$ each outer; stop at $|\Delta k| < 10^{- 10}$.
-   **GMRES(**$m$**=20):** restarted, modified Gram–Schmidt, Givens rotations, stop at $\parallel r \parallel < 10^{- 8} \parallel b \parallel$; the same $S_{8}$ diamond-difference sweep as Chapter 2 (100 mfp slab, 1000 cells); compared with source iteration (stop when successive iterates differ by $< 10^{- 8}$ relative) and with DSA.
-   **Autocorrelation:** Metropolis chain for hydrogen ($\alpha = 0.9$), $2 \times 10^{5}$ steps after 10 000 equilibration steps; $\tau_{int}$ by Sokal’s automatic window (stop the sum at $t \geq 6\tau_{int}$) \[24\].
