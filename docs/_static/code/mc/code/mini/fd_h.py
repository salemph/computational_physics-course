# fd_h.py -- hydrogen radial equation by finite differences.   Hook: GRID - MATRIX - SOLVE - CHECK
import numpy as np
from scipy.linalg import eigh_tridiagonal
R, n, l = 60.0, 2000, 0
h = R/(n + 1); r = h*np.arange(1, n + 1)                       # GRID, u(0) = u(R) = 0
d = 1/h**2 + l*(l + 1)/(2*r**2) - 1/r                          # MATRIX: diagonal
e = np.full(n - 1, -0.5/h**2)                                  #         off-diagonal
E, U = eigh_tridiagonal(d, e, select='i', select_range=(0, 3)) # SOLVE (4 lowest)
U /= np.sqrt(h)                                                # normalise: h*sum(u^2) = 1
print("E    =", np.round(E, 6))                                    # CHECK
print("exact=", np.round(-0.5/np.arange(l + 1, l + 5)**2, 6))
print("max |<u_i|u_j>| (i!=j) =", np.abs(h*U.T@U - np.eye(4)).max())
