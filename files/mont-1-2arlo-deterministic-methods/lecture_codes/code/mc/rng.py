"""rng.py -- portable 48-bit multiplicative congruential generator.

x_{n+1} = g * x_n  mod 2^48,   g = 5^19   (the classic MCNP4 generator).
xi_n    = x_n / 2^48  in (0,1).

The multiplication is split into 24-bit halves so that the *same* integer
arithmetic can be written in Fortran 90 with 64-bit integers without
overflow.  Python and Fortran therefore produce bit-identical streams,
which lets us cross-check the two implementations history by history.
"""
G = 5**19
G_HI, G_LO = G >> 24, G & 0xFFFFFF
M24 = 1 << 24
M48 = 1 << 48


class LCG48:
    def __init__(self, seed=19073486328125):
        self.x = seed % M48
        if self.x % 2 == 0:          # multiplicative LCG needs an odd seed
            self.x += 1

    def next(self):
        x = self.x
        x_hi, x_lo = x >> 24, x & 0xFFFFFF
        # (x*g) mod 2^48 using only products < 2^48  (mirrors the Fortran code)
        mid = (x_hi * G_LO + x_lo * G_HI) % M24
        self.x = (x_lo * G_LO + mid * M24) % M48
        return self.x / M48


class BadLCG:
    """Kalos & Whitlock (2008) Eq. 9.22: lambda = 2^18+1, P = 2^35, b = 1."""
    def __init__(self, seed=314159265):
        self.x = seed

    def next(self):
        self.x = ((2**18 + 1) * self.x + 1) % (2**35)
        return self.x / 2**35
