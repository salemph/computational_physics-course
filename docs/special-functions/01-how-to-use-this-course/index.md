# How to use this course

This course is the sequel to *The Numerov Method for the One-Dimensional Schrödinger Equation* [1]. It treats the four families of special functions that a physicist meets first when the Schrödinger equation is separated in three dimensions:

| Chapter | Special function | Where it appears | Schrödinger problem solved with Numerov |
|---|---|---|---|
| 1 | Generalised Laguerre polynomials $L_n^{(\alpha)}$ | radial Coulomb problem | hydrogen atom |
| 2 | Legendre polynomials and associated functions $P_l^m$ | polar-angle equation | rigid rotor / angular equation |
| 3 | Cylindrical Bessel functions $J_m$ | radial equation in polar coordinates | particle in a circular (cylindrical) well |
| 4 | Spherical Bessel functions $j_l$ | radial equation for $V=0$ | particle in a spherical well |

Every chapter has the same structure, which mirrors the first course:

1. **The function**: definition, differential equation, the main formulas, with numbered citations to the NIST *Digital Library of Mathematical Functions* (DLMF) [2] and to standard textbooks; each chapter ends with its own reference list, and the complete bibliography is at the end of the document.
2. **The physics**: how the function arises from the Schrödinger equation, and the exact solution.
3. **Analytical scheme**: the formulas the program uses, written *before* the code — Part A (computing the function itself) and Part B (solving the Schrödinger equation with Numerov).
4. **Logic charts.**
5. **Codes**: a Python 3 program and a Fortran 2008 program implementing the same algorithms. They agree to all printed digits.
6. **Results, normalisation and verification.**
7. **Error analysis and convergence plots.**
8. **Worked examples and exercises with answers.**

Units: $\hbar = m = 1$ throughout (and atomic units, $e = 4\pi\varepsilon_0 = 1$, for hydrogen).

**Software.** Python 3 with NumPy [3], SciPy [4], Matplotlib and mpmath [5] (used only as a 50-digit *reference*, never inside the algorithms), SymPy [6] for symbolic checks; gfortran (Fortran 2008 [7; 8] is needed for the intrinsics `log_gamma`, `gamma` and `bessel_jn`).

```bash
python3 ch1_laguerre_hydrogen.py        # likewise ch2_..., ch3_..., ch4_...
gfortran -O2 -o ch1 ch1_laguerre_hydrogen.f90 && ./ch1    # likewise ch2 ... ch4
python3 plot_fortran_results.py         # plots the .dat files written by the Fortran codes
```

## References for this chapter

[1] *The Numerov Method for the One-Dimensional Schrödinger Equation*, companion course notes (first volume of this series) (2026).

[2] F. W. J. Olver, A. B. Olde Daalhuis, D. W. Lozier, B. I. Schneider, R. F. Boisvert, C. W. Clark et al. (eds.), *NIST Digital Library of Mathematical Functions*, https://dlmf.nist.gov (online, continuously updated).

[3] C. R. Harris et al., "Array programming with NumPy", *Nature* **585**, 357–362 (2020).

[4] P. Virtanen et al., "SciPy 1.0: fundamental algorithms for scientific computing in Python", *Nature Methods* **17**, 261–272 (2020).

[5] The mpmath development team, *mpmath: a Python library for arbitrary-precision floating-point arithmetic*, https://mpmath.org.

[6] A. Meurer et al., "SymPy: symbolic computing in Python", *PeerJ Computer Science* **3**, e103 (2017).

[7] ISO/IEC 1539-1:2010, *Information technology — Programming languages — Fortran — Part 1: Base language* (Fortran 2008).

[8] M. Metcalf, J. Reid and M. Cohen, *Modern Fortran Explained: Incorporating Fortran 2018*, Oxford University Press (2018).
