Part VII — Exercises
====================

1.  *Order from two grids.* Using the Problem 1 Part A table, compute

    :math:`p = \log_{2}\left\lbrack \varepsilon(h)/\varepsilon(h/2) \right\rbrack`

    for every pair of rows and explain the last value (17.6).
2.  *A better start.* In Part A use the third-order Taylor start

    :math:`\psi_{1} = kh - (kh)^{3}/6`. Predict, then measure, the

    global order.
3.  *Points per wavelength.* For the box, find the smallest :math:`N`

    that gives :math:`E_{10}` with relative error :math:`< 10^{- 6}`.

    Express the result as points per wavelength and compare with the

    rule of thumb of Part I.
4.  *Dispersion relation.* Replace :math:`e^{ikx}` by

    :math:`e^{ik_{h}x}` (with the discrete :math:`k_{h}` of Part I) in

    the starting values and in the extraction of :math:`A`, :math:`B` in

    Problem 2. Does the error decrease? Why?
5.  *Thick barrier.* Compute :math:`T` for :math:`V_{0} = 5`,

    :math:`a = 6`, :math:`E = 1`. Compare with the WKB estimate

    :math:`T \approx e^{- 2\kappa a}`. What limits the accuracy, and

    what happens to :math:`R + T`?
6.  *Smooth barrier.* Replace the square barrier by

    :math:`V(x) = V_{0}/\cosh^{2}(x/w)`, whose exact :math:`T` is known.

    Show that no correction is needed to obtain fourth order.
7.  *One-sided shooting.* Modify Problem 3 to integrate from

    :math:`- L` to :math:`+ L` and require :math:`\psi_{N} = 0`. For

    which :math:`L` does the bisection still converge to :math:`E_{0}`?

    Explain with fault no. 4.
8.  *Anharmonic oscillator.* Use the Problem 3 code for

    :math:`V = x^{2}/2 + \lambda x^{4}` with :math:`\lambda = 0.1`.

    Check against first-order perturbation theory

    :math:`\Delta E_{n} = \frac{3\lambda}{4}\left( 2n^{2} + 2n + 1 \right)`

    for small :math:`\lambda`.
9.  *Finite square well.* Turn Problem 2 into a bound-state problem

    with :math:`V = - V_{0}` for :math:`x < a/2` using the

    shooting/matching method of Problem 3 and the discontinuity

    correction of Problem 2. Verify the even-state condition

    :math:`q\tan(qa/2) = \kappa` with

    :math:`q = \sqrt{2\left( V_{0} - E \right)}`,

    :math:`\kappa = \sqrt{2E}`.
10. *Round-off.* Repeat the :math:`E_{0}` study of Problem 3 in single

    precision (Fortran ``real(4)``) and locate the new optimum

    :math:`h`.
