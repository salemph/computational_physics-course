#!/usr/bin/env python3
"""Exercise 3.2 -- cost of LCG skip-ahead by square-and-multiply.

x_{n+k} = g^k x_n mod 2^48: one squaring per bit of k and one multiplication per non-zero bit, at most
2 ceil(log2 k) modular products.  For k = 1e12: 40 bits, 13 of them non-zero.   Run:  python3 ex3_2.py
"""
G, M = 5 ** 19, 1 << 48


def skip(x, k):
    """returns g^k x mod 2^48 and the number of modular products used"""
    gk, base, prods = 1, G, 0
    while k:
        if k & 1:
            gk = gk * base % M; prods += 1
        base = base * base % M; prods += 1
        k >>= 1
    return gk * x % M, prods + 1


x0 = 19073486328125
for k in (1000, 10 ** 6, 10 ** 12):
    x, prods = skip(x0, k)
    line = f"k = {k:.0e}: {k.bit_length()} bits, {bin(k).count('1')} non-zero -> {prods} modular products"
    if k <= 10 ** 6:
        y = x0
        for _ in range(k):
            y = y * G % M
        line += f";  check by stepping: {'identical' if y == x else 'DIFFERENT'}"
    print(line + f";  x = {x}")
