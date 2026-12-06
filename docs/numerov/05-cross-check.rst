Part V — Cross-check of the Fortran and Python implementations
==============================================================

All three Fortran programs reproduce the Python tables digit for digit
(the only differences are in the last digit of quantities at the
round-off level, e.g. :math:`1.2 \times 10^{- 12}` vs
:math:`1.5 \times 10^{- 12}`). The Fortran programs write their data to
``.dat`` files; ``plot_fortran_results.py`` draws the following figure
from them.

.. figure:: media/image16.png
   :width: 5.83333in

   Convergence plots produced from the Fortran output files. Left:    Problem 1; centre: Problem 2 (three treatments of the discontinuity);    right: Problem 3.