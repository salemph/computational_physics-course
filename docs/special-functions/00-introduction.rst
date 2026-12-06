How to use this course
======================

This course is the sequel to \*The Numerov Method for the One-Dimensional
Schrödinger Equation\*. It treats the four families of special functions
that a physicist meets first when the Schrödinger equation is separated
in three dimensions:

.. code-block:: text

.. code-block:: text

   +-------------+--------------------------
   +-----------------+---------------------+


| *Chapter*

| *Special function*

| \*Where it

| \*Schrödinger

|
 

|  

|  

| appears\*

| problem solved with

|
 

|  

|  

|  

| Numerov\*

|

.. code-block:: text

   +=============+==========================+=================+=====================+


| 1

| Generalised Laguerre

| radial Coulomb

| hydrogen atom

|
 

|  

| polynomials

| problem

|  

|
 

|  

| :math:`L_{n}^{(\alpha)}`

|  

|  

|

.. code-block:: text

   +-------------+--------------------------
   +-----------------+---------------------+


| 2

| Legendre polynomials and

| polar-angle

| rigid rotor /

|
 

|  

| associated functions

| equation

| angular equation

|
 

|  

| :math:`P_{l}^{m}`

|  

|  

|

.. code-block:: text

   +-------------+--------------------------
   +-----------------+---------------------+


| 3

| Cylindrical Bessel

| radial equation

| particle in a

|
 

|  

| functions :math:`J_{m}`

| in polar

| circular

|
 

|  

|  

| coordinates

| (cylindrical) well

|

.. code-block:: text

   +-------------+--------------------------
   +-----------------+---------------------+


| 4

| Spherical Bessel

| radial equation

| particle in a

|
 

|  

| functions :math:`j_{l}`

| for

| spherical well

|
 

|  

|  

| :math:`V = 0`

|  

|

.. code-block:: text

   +-------------+--------------------------
   +-----------------+---------------------+


Every chapter has the same structure, which mirrors the first course:

1. *The function*: definition, differential equation, the main

   formulas, with references to the NIST \*Digital Library of

   Mathematical Functions\* (DLMF) and to standard textbooks.
2. *The physics*: how the function arises from the Schrödinger

   equation, and the exact solution.
3. *Analytical scheme*: the formulas the program uses, written

   *before* the code — Part A (computing the function itself) and Part B

   (solving the Schrödinger equation with Numerov).
4. *Logic charts.*
5. *Codes*: a Python 3 program and a Fortran 2008 program implementing

   the same algorithms. They agree to all printed digits.
6. *Results, normalisation and verification.*
7. *Error analysis and convergence plots.*
8. *Worked examples and exercises with answers.*

Units: :math:`\hslash = m = 1` throughout (and atomic units,
:math:`e = 4\pi\varepsilon_{0} = 1`, for hydrogen).

*Software.* Python 3 with NumPy, SciPy, Matplotlib and mpmath (used
only as a 50-digit *reference*, never inside the algorithms); gfortran
(Fortran 2008 is needed for the intrinsics ``log_gamma``, ``gamma`` and
``bessel_jn``).

::

   python3 ch1_laguerre_hydrogen.py        # likewise ch2_..., ch3_..., ch4_...

   gfortran -O2 -o ch1 ch1_laguerre_hydrogen.f90 && ./ch1    # likewise ch2 ... ch4

   python3 plot_fortran_results.py         # plots the .dat files written by the Fortran codes
