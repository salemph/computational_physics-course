#!/usr/bin/env python3
"""Special functions, Chapter 4, Exercise 1 -- Rayleigh's formula and the cross product, symbolically.

j_l = (-x)^l (1/x d/dx)^l sin(x)/x,   y_l = -(-x)^l (1/x d/dx)^l cos(x)/x,
and the cross product j_l y_{l-1} - j_{l-1} y_l = 1/x^2 (DLMF 10.50).   Run:  python3 ch4_ex1.py  (needs SymPy)
"""
import sympy as sp

x = sp.symbols('x', positive=True)


def rayleigh(l, f):
    g = f / x
    for _ in range(l):
        g = sp.diff(g, x) / x
    return sp.simplify((-x) ** l * g)


if __name__ == "__main__":
    j = {l: rayleigh(l, sp.sin(x)) for l in range(4)}
    y = {l: -rayleigh(l, sp.cos(x)) for l in range(4)}
    for l in range(3):
        print(f"j_{l}(x) = {sp.simplify(sp.expand(j[l]))}")
        print(f"y_{l}(x) = {sp.simplify(sp.expand(y[l]))}")
    for l in (1, 2, 3):
        cross = sp.simplify(j[l] * y[l - 1] - j[l - 1] * y[l])
        print(f"j_{l} y_{l-1} - j_{l-1} y_{l} = {cross}")
    # cross-check against SymPy's own spherical Bessel functions
    print("check j_2 against sympy.jn:", sp.simplify(sp.expand_func(sp.jn(2, x)) - j[2]) == 0)
    print("check y_2 against sympy.yn:", sp.simplify(sp.expand_func(sp.yn(2, x)) - y[2]) == 0)
