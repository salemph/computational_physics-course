# Verification and error-analysis toolkit

Each program applies the following checks, which the student should regard as compulsory for any numerical work on special functions:

| Check | What it tests |
|---|---|
| comparison with a 50-digit reference (mpmath [5]) | absolute accuracy of the function values |
| independent identity (Jacobi–Anger, cross product, $\sum w_i$, closed forms) | correctness without any reference software |
| comparison with SciPy [4] / Fortran intrinsic `bessel_jn` [7] | independent implementation |
| normalisation $\int u^2 = 1$ (Simpson) | eigenfunction scale; Simpson has $O(h^4)$ error, consistent with Numerov |
| comparison with the exact eigenfunction built from Part A | shape of the numerical solution |
| orthogonality, parity, node count | Sturm–Liouville structure |
| expectation values ($\langle r\rangle$, $\langle r^2\rangle$, $\langle\cos^2\theta\rangle$, virial theorem) | physics content of the wavefunction |
| observed order $p$ from a sequence of grids | correct implementation of a 4th-order method |
| Richardson extrapolation $E_R = (16E_{h/2}-E_h)/15$ [24] | consistency of the $h^4$ error model |
| round-off floor, box-size truncation | limits of attainable accuracy |
