#!/usr/bin/env python3
"""Exercise 2.2 -- consequences of the Legendre generating function g(mu, t) = (1 - 2 mu t + t^2)^{-1/2}.

P_l(1) = 1, P_l(-mu) = (-1)^l P_l(mu), and (l+1) P_{l+1} = (2l+1) mu P_l - l P_{l-1}, checked by expanding g
in powers of t (Taylor coefficients by SymPy) and numerically.   Run:  python3 ex2_2.py
"""
import numpy as np
import sympy as sp

mu, t = sp.symbols('mu t')
g = (1 - 2 * mu * t + t ** 2) ** sp.Rational(-1, 2)
ser = sp.series(g, t, 0, 7).removeO()
P = [sp.expand(ser.coeff(t, l)) for l in range(7)]
for l in range(7):
    print(f"P_{l}(mu) = {P[l]}    P_{l}(1) = {P[l].subs(mu, 1)}    "
          f"P_{l}(-mu) - (-1)^{l} P_{l}(mu) = {sp.simplify(P[l].subs(mu, -mu) - (-1) ** l * P[l])}")
for l in range(1, 6):
    print(f"recurrence l = {l}: (l+1)P_(l+1) - (2l+1) mu P_l + l P_(l-1) = "
          f"{sp.simplify((l + 1) * P[l + 1] - (2 * l + 1) * mu * P[l] + l * P[l - 1])}")
x = np.linspace(-1, 1, 7)
print("numerical check against numpy.polynomial.legendre:",
      max(abs(float(P[5].subs(mu, xi)) - np.polynomial.legendre.legval(xi, [0] * 5 + [1])) for xi in x))
