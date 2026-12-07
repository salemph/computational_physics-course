#!/usr/bin/env python3
"""Exercise 6.4 -- sampling error of a coverage frequency.

The fraction of 1000 independent replicas whose +-1 sigma interval contains the true value has mean 0.683 and
standard deviation sqrt(0.683 x 0.317/1000) = 0.0147.  Simulated with Gaussian estimates.   Run:  python3 ex6_4.py
"""
import numpy as np

rng = np.random.default_rng(9)
s = np.sqrt(0.683 * 0.317 / 1000)
cov = [np.mean(np.abs(rng.standard_normal(1000)) < 1) for _ in range(5000)]
print(f"predicted spread: {s:.4f};  simulated: mean {np.mean(cov):.4f}, std {np.std(cov):.4f}")
print(f"observed 0.660-0.690 lie within {abs(0.660 - 0.683) / s:.1f} sigma; a coverage of 0.096 is {abs(0.096 - 0.683) / s:.0f} sigma away")
