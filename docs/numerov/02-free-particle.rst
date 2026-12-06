Part II — Problem 1: The free particle
======================================

Physics and analytical solution
-------------------------------
For :math:`V = 0` the Schrödinger equation is :math:`\psi'' = -k^2 \psi`. Its general solution is :math:`\psi(x) = A e^{ikx} + B e^{-ikx}`. 

Numerical scheme
----------------
For the unbounded free particle (Part A), we integrate with Numerov and measure the global error vs. step :math:`h`. For the particle in a box (Part B), we impose :math:`\psi(0) = \psi(L) = 0` and use shooting + bisection to find the eigenvalues.

Python 3 code
-------------
Here is the actual interactive Python code for this problem. You can edit it and click **Run** to see the results directly in your browser.

.. pyodide::
   :packages: numpy matplotlib
   :editable:

   import numpy as np
   import matplotlib.pyplot as plt

   # Numerov core
   def numerov(k2, psi0, psi1, h):
       N = len(k2)
       c = 1.0 + h * h * k2 / 12.0
       psi = np.zeros(N)
       psi[0], psi[1] = psi0, psi1
       for n in range(1, N - 1):
           psi[n + 1] = ((12.0 - 10.0 * c[n]) * psi[n] - c[n - 1] * psi[n - 1]) / c[n + 1]
       return psi

   # Part A: Free particle
   k = 2.0
   X = 10.0
   N = 200
   h = X / N
   x = np.linspace(0.0, X, N + 1)
   k2 = np.full_like(x, k * k)

   psi = numerov(k2, 0.0, np.sin(k * h), h)
   exact = np.sin(k * x)

   # Plotting
   plt.figure(figsize=(8, 4))
   plt.plot(x, exact, color="#888888", lw=1, label="exact sin(kx)")
   plt.plot(x[::4], psi[::4], "o", ms=4, color="#2a78d6", label="Numerov")
   plt.xlabel("x")
   plt.ylabel("Psi(x)")
   plt.legend()
   plt.tight_layout()
  
   
Results, normalisation and verification
---------------------------------------
.. list-table:: Part A — accuracy of the integration
   :header-rows: 1

   * - N
     - h
     - error (exact start)
     - ratio
     - error (Taylor start)
     - ratio
   * - 25
     - 0.400
     - 1.55e-02
     - —
     - 1.14e-01
     - —
   * - 50
     - 0.200
     - 1.01e-03
     - 15.4
     - 2.71e-02
     - 4.2
   * - 100
     - 0.100
     - 6.29e-05
     - 16.1
     - 6.69e-03
     - 4.1
   * - 200
     - 0.050
     - 3.92e-06
     - 16.0
     - 1.67e-03
     - 4.0

.. list-table:: Part B — box of length L=1, N=200
   :header-rows: 1

   * - n
     - E Numerov
     - E exact
     - rel. error
     - ∫ψ²dx
     - max|ψ − ψ_ex|
   * - 1
     - 4.934802199274
     - 4.934802200545
     - 2.6e-10
     - 1.000000000000
     - 1.6e-11
   * - 2
     - 19.739208722038
     - 19.739208802179
     - 4.1e-09
     - 1.000000000000
     - 1.3e-11
   * - 3
     - 44.413218892273
     - 44.413219804902
     - 2.1e-08
     - 1.000000000000
     - 5.4e-12

Fortran 90 code
---------------
The equivalent Fortran 90 code is available in the attached course materials.

.. literalinclude:: ../../lecture/Numerov/Numerov_codes/fortran/p1_free_particle.f90
   :language: fortran
   :linenos:
