# 8.5 Hybrid methods: the modern answer

The two families are complementary, and the most powerful production schemes combine them.

-   **CADIS / FW-CADIS** \[13\]: a coarse deterministic *adjoint* solution $\phi^{\dagger}$ gives the importance of every region of phase space to the detector. The Monte Carlo source is biased in proportion to $\phi^{\dagger}q$ and weight windows are set to $\propto 1/\phi^{\dagger}$. In the zero-variance limit every particle contributes the same score (compare the zero-variance property of VMC, Eq. 1.8). Our MAVRIC input for Problem A is exactly this scheme.
-   **Acceleration of Monte Carlo criticality calculations** with coarse-mesh deterministic (CMFD) solutions to converge the fission source faster — the cure for Pitfall 1 of Chapter 1.
-   **Deterministic codes with Monte Carlo cross sections**: lattice calculations by Monte Carlo provide homogenised group constants for nodal diffusion.
