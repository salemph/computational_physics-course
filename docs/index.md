# Computational Physics

Course notes on numerical methods for physics by **Mohamed Salem**: the Numerov method, the special functions of mathematical physics, and Monte Carlo and deterministic methods for particle transport. Every course is organised as *subjects* (parts and chapters) and *sub-subjects* (sections), and every program can be run directly from the page.

```{admonition} Running the programs on these pages
:class: tip
Every program listing has a **▶ Run** button. **Python** runs inside your browser (Pyodide/WebAssembly with NumPy, SciPy, Matplotlib and mpmath — the first run downloads the interpreter, about 30 MB, and is cached afterwards). **Fortran** is compiled with gfortran and run on the public [Compiler Explorer](https://godbolt.org) service. Press **Edit** to change the code or the **arguments** field to change the parameters; **Download** gives the original file. The recorded output of the repository version is shown under each program for comparison.
```

## 01 · [Numerov Method and Quantum Problems](numerov/index)

Fourth-order integration of the Schrödinger equation: free particle, square barrier and harmonic oscillator — starting values, discontinuities, instability, convergence and round-off.

## 02 · [Special Functions in Mathematical Physics](special-functions/index)

Laguerre, Legendre, cylindrical and spherical Bessel functions: recurrences and their stability, Gauss quadrature, Frobenius starts — hydrogen atom, rigid rotor, circular and spherical wells.

## 03 · [Monte Carlo and Deterministic Methods](monte-carlo-deterministic-methods/index)

Neutron transport by Monte Carlo and by deterministic solvers (S_N, diffusion, collision probabilities), resonance self-shielding, iterative methods, convergence theory, production codes — and the hydrogen atom by both families.

```{toctree}
:hidden:
:maxdepth: 1

numerov/index
special-functions/index
monte-carlo-deterministic-methods/index
```
