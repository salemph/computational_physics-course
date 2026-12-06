Part VI — Summary
=================

+---------------+--------------------------+--------------------------+--------------------------+
|               | **Free particle**        | **Square barrier**       | **Harmonic oscillator**  |
+===============+==========================+==========================+==========================+
| Spectrum      | continuous (discrete in  | continuous               | discrete                 |
|               | a box)                   |                          |                          |
+---------------+--------------------------+--------------------------+--------------------------+
| Numerov use   | initial value / shooting | backward complex         | two-sided shooting +     |
|               | to :math:`\psi(L) = 0`   | integration              | matching                 |
+---------------+--------------------------+--------------------------+--------------------------+
| Normalisation | Simpson (box); none      | incident amplitude, flux | Simpson                  |
|               | possible on              | :math:`R + T = 1`        |                          |
|               | :math:`\mathbb{R}`       |                          |                          |
+---------------+--------------------------+--------------------------+--------------------------+
| Main fault    | starting values          | discontinuous :math:`V`  | instability in forbidden |
| met           |                          |                          | region                   |
+---------------+--------------------------+--------------------------+--------------------------+
| Observed      | 4 (2 with Taylor start)  | 2 naive, 4 corrected     | 4                        |
| order         |                          |                          |                          |
+---------------+--------------------------+--------------------------+--------------------------+
| Best accuracy | .. math:: \sim 10^{- 11} | .. math:: \sim 10^{- 12} | .. math:: \sim 10^{- 12} |
| reached       |                          |                          |                          |
+---------------+--------------------------+--------------------------+--------------------------+

Key messages:

1. Numerov is a cheap fourth-order integrator for
   :math:`\psi'' = - k^{2}\psi`; the observed ratio 16 on halving
   :math:`h` is the signature of correct implementation.
2. The order is only realised if the starting values are accurate
   enough, the potential is smooth (or its discontinuities are treated
   explicitly) and integration never proceeds into a classically
   forbidden region.
3. Normalisation, orthogonality, the virial theorem and current
   conservation are necessary checks — but only comparison with exact
   results or grid refinement measures the *error*.
4. Grid refinement cannot go below the round-off floor; Richardson
   extrapolation is the cheap way to gain extra digits.
