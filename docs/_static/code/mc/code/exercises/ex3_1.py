#!/usr/bin/env python3
"""Exercise 3.1 -- stability of the recurrence for the exponential integrals E_n(x).

E_{n+1}(x) = [e^{-x} - x E_n(x)]/n.  The homogeneous solution (-x)^n/n! shows that an error made at step m is
multiplied by prod (x/j): it decays once n > x, so FORWARD recurrence is stable; backward it is multiplied by
j/x and grows.   Run:  python3 ex3_1.py
"""
import numpy as np
from scipy.special import expn

for x in (0.5, 5.0, 20.0):
    E = [expn(1, x)]
    for n in range(1, 30):
        E.append((np.exp(-x) - x * E[-1]) / n)
    fwd = max(abs(E[n] - expn(n + 1, x)) / expn(n + 1, x) for n in range(30))
    B = [expn(30, x)]                                   # backward from n = 30
    for n in range(29, 0, -1):
        B.append((np.exp(-x) - n * B[-1]) / x)          # E_n = (e^{-x} - n E_{n+1})/x
    B = B[::-1]
    bwd = max(abs(B[n] - expn(n + 1, x)) / expn(n + 1, x) for n in range(30))
    print(f"x = {x:5.1f}:  max rel. error forward {fwd:.1e}   backward {bwd:.1e}")
print("Each step multiplies an error by x/n forward and by n/x backward.  For n > x forward recurrence is stable")
print("(x = 0.5, 5); for x = 20 the first 20 forward steps amplify it by ~x^n/n! (1e-9 here), and backward")
print("recurrence from n = 30 is then the stable direction -- the rule depends on n versus x.")
