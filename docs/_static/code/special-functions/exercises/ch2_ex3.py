#!/usr/bin/env python3
"""Special functions, Chapter 2, Exercise 3 -- why the Runge function converges slowly.

For f analytic inside the Bernstein ellipse with foci +-1 and semi-axis sum rho, the Gauss-Legendre error
decays like rho^{-2n}.  1/(1+25x^2) has poles at +-i/5, so rho = 0.2 + sqrt(1.04) = 1.2198.
int_{-1}^{1} dx/(1+25x^2) = (2/5) arctan 5.   Run:  python3 ch2_ex3.py
"""
import numpy as np


def gauss_legendre(n):
    """nodes and weights (Golub-Welsch: eigenvalues of the Jacobi matrix)"""
    k = np.arange(1, n)
    J = np.diag(k / np.sqrt(4.0 * k * k - 1), 1); J = J + J.T
    x, V = np.linalg.eigh(J)
    return x, 2 * V[0] ** 2


if __name__ == "__main__":
    f = lambda x: 1 / (1 + 25 * x * x)
    exact = 0.4 * np.arctan(5)
    rho = 0.2 + np.sqrt(1.04)
    print(f"rho = {rho:.4f}")
    print(f"{'n':>4} {'|error|':>10} {'rho^-2n':>10} {'ratio':>7}")
    for n in (5, 10, 20, 30, 40, 50, 60, 80):
        x, w = gauss_legendre(n)
        err = abs(np.sum(w * f(x)) - exact)
        print(f"{n:4d} {err:10.2e} {rho ** (-2 * n):10.2e} {err / rho ** (-2 * n):7.2f}")
    print("The error follows rho^{-2n}: at n = 40 both are 1.3e-7.  An entire function (e.g. e^x) converges")
    print("super-geometrically; a function with a pole close to [-1, 1] converges slowly.")
