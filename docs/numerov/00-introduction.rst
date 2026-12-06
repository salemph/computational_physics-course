Table of Contents
=================

`How to use these notes <#how-to-use-these-notes>`__
`4 <#how-to-use-these-notes>`__

`Part I — The Numerov method <#part-i-the-numerov-method>`__
`5 <#part-i-the-numerov-method>`__

`The mathematical problem <#the-mathematical-problem>`__
`5 <#the-mathematical-problem>`__

`Derivation <#derivation>`__ `5 <#derivation>`__

`Physical and geometrical
interpretation <#physical-and-geometrical-interpretation>`__
`6 <#physical-and-geometrical-interpretation>`__

`Error of the method <#error-of-the-method>`__
`6 <#error-of-the-method>`__

`Strengths and faults (limitations) of the Numerov
method <#strengths-and-faults-limitations-of-the-numerov-method>`__
`7 <#strengths-and-faults-limitations-of-the-numerov-method>`__

`How eigenvalues are found: the shooting
idea <#how-eigenvalues-are-found-the-shooting-idea>`__
`7 <#how-eigenvalues-are-found-the-shooting-idea>`__

`Generic logic chart of the Numerov
integrator <#generic-logic-chart-of-the-numerov-integrator>`__
`8 <#generic-logic-chart-of-the-numerov-integrator>`__

`Tools for verification and error analysis used
throughout <#tools-for-verification-and-error-analysis-used-throughout>`__
`8 <#tools-for-verification-and-error-analysis-used-throughout>`__

`Part II — Problem 1: The free
particle <#part-ii-problem-1-the-free-particle>`__
`10 <#part-ii-problem-1-the-free-particle>`__

`Physics and analytical solution <#physics-and-analytical-solution>`__
`10 <#physics-and-analytical-solution>`__

`Numerical scheme <#numerical-scheme>`__ `10 <#numerical-scheme>`__

`Logic chart <#logic-chart>`__ `11 <#logic-chart>`__

`Python 3 code <#python-3-code>`__ `11 <#python-3-code>`__

`Fortran 90 code <#fortran-90-code>`__ `14 <#fortran-90-code>`__

`Results, normalisation and
verification <#results-normalisation-and-verification>`__
`16 <#results-normalisation-and-verification>`__

`Error analysis and convergence <#error-analysis-and-convergence>`__
`18 <#error-analysis-and-convergence>`__

`Part III — Problem 2: The square potential
barrier <#part-iii-problem-2-the-square-potential-barrier>`__
`19 <#part-iii-problem-2-the-square-potential-barrier>`__

`Physics and analytical solution <#physics-and-analytical-solution-1>`__
`19 <#physics-and-analytical-solution-1>`__

`Numerical scheme <#numerical-scheme-1>`__ `19 <#numerical-scheme-1>`__

`Logic chart <#logic-chart-1>`__ `20 <#logic-chart-1>`__

`Python 3 code <#python-3-code-1>`__ `21 <#python-3-code-1>`__

`Fortran 90 code <#fortran-90-code-1>`__ `23 <#fortran-90-code-1>`__

`Results, normalisation and
verification <#results-normalisation-and-verification-1>`__
`25 <#results-normalisation-and-verification-1>`__

`Error analysis and convergence <#error-analysis-and-convergence-1>`__
`26 <#error-analysis-and-convergence-1>`__

`Part IV — Problem 3: The quantum harmonic
oscillator <#part-iv-problem-3-the-quantum-harmonic-oscillator>`__
`28 <#part-iv-problem-3-the-quantum-harmonic-oscillator>`__

`Physics and analytical solution <#physics-and-analytical-solution-2>`__
`28 <#physics-and-analytical-solution-2>`__

`Numerical scheme <#numerical-scheme-2>`__ `28 <#numerical-scheme-2>`__

`Logic chart <#logic-chart-2>`__ `29 <#logic-chart-2>`__

`Python 3 code <#python-3-code-2>`__ `29 <#python-3-code-2>`__

`Fortran 90 code <#fortran-90-code-2>`__ `32 <#fortran-90-code-2>`__

`Results, normalisation and verification <#section>`__ `35 <#section>`__

`Error analysis and convergence <#error-analysis-and-convergence-2>`__
`36 <#error-analysis-and-convergence-2>`__

`Part V — Cross-check of the Fortran and Python
implementations <#part-v-cross-check-of-the-fortran-and-python-implementations>`__
`38 <#part-v-cross-check-of-the-fortran-and-python-implementations>`__

`Part VI — Summary <#part-vi-summary>`__ `39 <#part-vi-summary>`__

`Part VII — Exercises <#part-vii-exercises>`__
`40 <#part-vii-exercises>`__

`References <#references>`__ `41 <#references>`__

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
