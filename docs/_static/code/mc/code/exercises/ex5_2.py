#!/usr/bin/env python3
"""Exercise 5.2 -- GMRES minimises the residual over the Krylov space and terminates in d steps.

If A = I - K is diagonalisable with d distinct eigenvalues, p(z) = prod (1 - z/lambda_i) annihilates r0, so GMRES
(exact arithmetic) converges in at most d iterations.  Demonstration on a 200 x 200 matrix with d = 6 distinct
eigenvalues, with a plain Arnoldi-GMRES.   Run:  python3 ex5_2.py
"""
import numpy as np

rng = np.random.default_rng(3)
n, d = 200, 6
lam = np.array([0.2, 0.5, 0.9, 1.3, 2.0, 3.5])
Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
A = Q @ np.diag(np.repeat(lam, n // d + 1)[:n]) @ Q.T
b = rng.standard_normal(n)


def gmres_residuals(A, b, m):
    beta = np.linalg.norm(b); V = [b / beta]; H = np.zeros((m + 1, m)); res = []
    for j in range(m):
        w = A @ V[j]
        for i in range(j + 1):
            H[i, j] = V[i] @ w; w = w - H[i, j] * V[i]
        H[j + 1, j] = np.linalg.norm(w)
        e1 = np.zeros(j + 2); e1[0] = beta
        y = np.linalg.lstsq(H[:j + 2, :j + 1], e1, rcond=None)[0]
        res.append(np.linalg.norm(H[:j + 2, :j + 1] @ y - e1) / beta)
        if res[-1] < 1e-10 or H[j + 1, j] < 1e-12:
            break
        V.append(w / H[j + 1, j])
    return res


r = gmres_residuals(A, b, 10)
for k, v in enumerate(r, 1):
    print(f"iteration {k}: relative residual {v:.2e}")
print(f"converged in {len(r)} iterations = number of distinct eigenvalues ({d}); one iteration = 1-D least squares.")
