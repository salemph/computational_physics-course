# How eigenvalues are found: the shooting idea

For a bound state the energy is unknown. We guess $E$, integrate from one boundary where $\psi$ is known, and check whether the other boundary condition is satisfied. The miss distance is a continuous function of $E$ whose zeros are the eigenvalues. They are bracketed by a coarse scan and refined by bisection, which halves the uncertainty in each step and cannot fail once a sign change is found [3, ch. 3; 15, §9.1].

```{figure} /numerov/_img/figures-fig_shooting.png
:alt: The shooting method for a particle in a box: (a) trial solutions for three energies, (b) the end value psi(L;E) as a function of the trial energy; its zeros are the eigenvalues.
:width: 100%
:align: center

The shooting method for a particle in a box: (a) trial solutions for three energies, (b) the end value $\psi(L;E)$ as a function of the trial energy; its zeros are the eigenvalues.
```
