#!/usr/bin/env python3
"""Exercise 7.2 -- He-3 count rate for a 10 microgram Cf-252 source and the counting time for 1 % statistics.

Count rate = S m R_np: S = specific neutron emission of Cf-252 (about 2.3e6 n/s per microgram -- check against
your nuclear-data reference), m = 10 microgram, R_np = reactions per source neutron from the transport run.
1 % statistics need 1e4 counts.   Run:  python3 ex7_2.py   (pass your computed R_np as an argument)
"""
import sys

S, m = 2.3e6, 10.0
R_np = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-6          # assumed value: replace by the computed one
rate = S * m * R_np
print(f"source strength S m = {S * m:.2e} n/s;  R_np = {R_np:.1e} per source neutron")
print(f"count rate = {rate:.1f} /s;  time for 1e4 counts (1 %): {1e4 / rate:.0f} s = {1e4 / rate / 60:.1f} min")
