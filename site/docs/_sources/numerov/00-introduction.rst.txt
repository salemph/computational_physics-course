How to use these notes
======================

These notes form a self-contained study unit on one of the most useful algorithms of computational quantum mechanics. Each of the three physical problems is treated in exactly the same order, so that the student can see how the same tool is adapted to different physics:

\* \*Physics and analytical solution\* — the exact result we will test against.
\* \*Numerical scheme\* — the discretised equations, boundary conditions and the algorithmic strategy (shooting, matching, scattering).
\* \*Logic chart\* — a flowchart of the program.
\* \*Codes\* — complete Python 3 and Fortran 90 programs. Both versions implement the same algorithm and give the same numbers to all printed digits.
\* \*Results, normalisation and verification\*.
\* \*Error analysis and convergence plots\*.

*Units used throughout:* :math:`\hbar = m = 1` (and :math:`\hbar = m = \omega = 1` for the oscillator). The time-independent Schrödinger equation then reads

.. math::

   \psi''(x) = -k^2(x)\psi(x), \quad k^2(x) = 2[E - V(x)]

In regions where :math:`k^2 > 0` (classically allowed) :math:`\psi` oscillates; where :math:`k^2 < 0` (classically forbidden) :math:`\psi` grows or decays exponentially. This sign change is the source of most of the practical difficulties discussed below.
