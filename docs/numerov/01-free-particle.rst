Free Particle
=============

In simple words. The free particle is the simplest case of the Schrödinger equation. We use this to test the basic propagation of the Numerov method.

Theory
------
For a free particle, the potential :math:`V(x) = 0`, so the Schrödinger equation becomes:

.. math::

   \frac{d^2\psi}{dx^2} = -k^2 \psi

Python Code
-----------
Below is the actual Python code for this problem. Sphinx pulls this directly from your repository.

.. literalinclude:: ../../lecture/Numerov/Numerov_codes/python/p1_free_particle.py
   :language: python
   :linenos:

Fortran Code
------------
The equivalent Fortran code:

.. literalinclude:: ../../lecture/Numerov/Numerov_codes/fortran/p1_free_particle.f90
   :language: fortran
   :linenos:
