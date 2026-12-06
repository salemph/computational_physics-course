
Summary
=======

+-----------+---------------------+---------------------------------------+-----------------------+---------------------+
|           | **Laguerre /        | **Legendre / angular**                | **Bessel**            | **spherical Bessel  |
|           | hydrogen**          |                                       | :math:`J_{m}` **/     | / spherical well**  |
|           |                     |                                       | circular well**       |                     |
+===========+=====================+=======================================+=======================+=====================+
| Stable    | forward recurrence  | forward (normalised) recurrence       | Miller (backward)     | Miller for          |
| way to    |                     |                                       |                       | :math:`j_{l}`,      |
| compute   |                     |                                       |                       | forward for         |
| the       |                     |                                       |                       | :math:`y_{l}`       |
| function  |                     |                                       |                       |                     |
+-----------+---------------------+---------------------------------------+-----------------------+---------------------+
| What      | explicit sum        | explicit sum; unnormalised overflow   | power series; forward | upward              |
| fails     | (cancellation)      |                                       | recurrence            | :math:`j_{l}`;      |
|           |                     |                                       | :math:`n > x`         | closed forms at     |
|           |                     |                                       |                       | small :math:`x`     |
+-----------+---------------------+---------------------------------------+-----------------------+---------------------+
| Gauss     | Gauss–Laguerre      | Gauss–Legendre                        | McMahon + Newton      | scan + Newton       |
| rule /    | (Newton,            |                                       |                       |                     |
| zeros     | Golub–Welsch)       |                                       |                       |                     |
+-----------+---------------------+---------------------------------------+-----------------------+---------------------+
| Liouville | :math:`u = rR`      | :math:`u = \sqrt{\sin\theta}\,\Theta` | :math:`u = \sqrt{r}R` | :math:`u = rR`      |
| variable  | (analytic)          | (not analytic)                        | (not analytic)        | (analytic)          |
+-----------+---------------------+---------------------------------------+-----------------------+---------------------+
| Shooting  | two-sided, turning  | two-sided, both poles                 | outward,              | outward,            |
|           | point               |                                       | :math:`u(1) = 0`      | :math:`u(1) = 0`    |
+-----------+---------------------+---------------------------------------+-----------------------+---------------------+
| Start     | naive start: order  | first nodes: order                    | first nodes: order    | naive start: order  |
| fault     | 2 (s), 3 (p)        | :math:`\min(4,2m)`, none for          | :math:`\min(4,2m)`    | 3 for :math:`l = 1` |
|           |                     | :math:`m = 0`                         |                       |                     |
+-----------+---------------------+---------------------------------------+-----------------------+---------------------+
| Cure      | Frobenius series    | Frobenius up to fixed                 | Frobenius up to fixed | Frobenius values    |
|           |                     | :math:`\theta_{s}`                    | :math:`r_{s}`         |                     |
+-----------+---------------------+---------------------------------------+-----------------------+---------------------+
| Accuracy  | .. math:: 10^{- 13} | .. math:: 10^{- 11}                   | .. math:: 10^{- 11}   | .. math:: 10^{- 11} |
| reached   |                     |                                       |                       |                     |
+-----------+---------------------+---------------------------------------+-----------------------+---------------------+

Key messages:

1. **Recurrences are the method of choice — in the stable direction.**
   Dominant solutions forwards, minimal solutions backwards (Miller).
   Explicit sums and closed forms are for small arguments only.
2. **Always verify with an identity that does not use the code being
   tested**: Jacobi–Anger, cross products, sums of weights,
   orthogonality, virial theorem.
3. **Separation of variables gives singular ODEs.** Numerov keeps its
   fourth order only if the solution is smooth on the integration
   interval: start from a Frobenius series at a fixed point, never at
   the first grid nodes of a non-analytic solution.
4. **A calculation can converge perfectly in** :math:`h` **and still be
   wrong** (angular equation, :math:`m = 0`: error
   :math:`1.7 \times 10^{- 2}` for every :math:`h`). Convergence studies
   are necessary, not sufficient; comparison with an exact limit is
   indispensable.
5. Richardson extrapolation and Gauss quadrature are cheap ways to gain
   digits — provided the error model (:math:`h^{4}`, analyticity)
   actually holds.
