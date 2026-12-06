Part IV — Problem 3: The quantum harmonic oscillator
====================================================

.. _physics-and-analytical-solution-2:

Physics and analytical solution
-------------------------------

.. math:: V(x) = \frac{1}{2}x^{2},\quad\quad\psi'' = - \left( 2E - x^{2} \right)\,\psi.

Square-integrable solutions exist only for

.. math:: E_{n} = n + \frac{1}{2},\quad\quad\psi_{n}(x) = \frac{1}{\pi^{1/4}\sqrt{2^{n}n!}}\, H_{n}(x)\, e^{- x^{2}/2},\quad\quad n = 0,1,2,\ldots

with Hermite polynomials :math:`H_{0} = 1`, :math:`H_{1} = 2x`,
:math:`H_{n + 1} = 2xH_{n} - 2nH_{n - 1}`. Useful exact properties for
verification:

- normalisation and orthogonality

  :math:`\langle\psi_{m}|\psi_{n}\rangle = \delta_{mn}`;
- :math:`\psi_{n}` has exactly :math:`n` nodes (oscillation theorem);
- *virial theorem*:

  :math:`\langle T\rangle = \langle V\rangle = E_{n}/2`;
- classical turning points :math:`x_{t} = \pm \sqrt{2E}`; beyond them

  :math:`\psi \sim e^{- x^{2}/2}` decays.

.. _numerical-scheme-2:

Numerical scheme
----------------

- Grid :math:`x_{j} = - L + jh`, :math:`h = 2L/N`, on a finite box

  :math:`\lbrack - L,L\rbrack` (:math:`L = 7` by default); boundary

  conditions :math:`\psi( \pm L) = 0`, justified because

  :math:`\psi_{n}( \pm L)` is astronomically small.
- *Why not shoot from one side only (fault no. 4)?* Beyond the right

  turning point the general solution is a mixture of

  :math:`e^{- x^{2}/2}` (physical) and :math:`e^{+ x^{2}/2}`

  (unphysical). Any error — round-off or an energy that is wrong by

  :math:`10^{- 6}` — excites the growing solution, which dominates

  exponentially. Integrating from :math:`- L` all the way to :math:`+ L`

  is therefore extremely ill-conditioned (Figure below, panel a).
- *Two-sided shooting.* Integrate *outward* from :math:`- L`

  (:math:`\psi_{0} = 0`, :math:`\psi_{1} = \eta`) and *inward* from

  :math:`+ L` (:math:`\psi_{N} = 0`, :math:`\psi_{N - 1} = \eta`). In

  both directions we integrate from the forbidden region towards the

  allowed region, so the physically decaying solution is the *growing*

  one in the direction of integration — a stable process. The two pieces

  meet at the node :math:`m` nearest the right turning point.
- *Matching function.* The two pieces must be proportional to each

  other. Instead of matching logarithmic derivatives (which has poles

  where :math:`\psi_{m} = 0`), we use the *discrete Wronskian*

  (Casoratian)

.. math:: D(E) = \psi_{m + 1}^{L}\psi_{m}^{R} - \psi_{m}^{L}\psi_{m + 1}^{R}.

- Because :math:`u_{j} = c_{j}\psi_{j}` satisfies

  :math:`u_{j + 1} + u_{j - 1} = \left( 12/c_{j} - 10 \right)\, u_{j}`,

  the quantity :math:`c_{m}c_{m + 1}D` is independent of :math:`m`, and

  :math:`D = 0` holds *exactly* when the two discrete solutions

  coincide — i.e. at the eigenvalue of the discrete problem.

  :math:`D(E)` is smooth and has no poles, so a scan + bisection is

  robust.

- After convergence the pieces are glued at :math:`m`, normalised with

  Simpson, the nodes are counted to identify :math:`n`, and the sign is

  fixed.

.. figure:: media/image12.png

.. _logic-chart-2:  Logic chart

-----------

.. figure:: media/image13.png

.. _python-3-code-2:  Python 3 code

File: ``p3_harmonic_oscillator.py``

::

   #!/usr/bin/env python3

   """

   Problem 3 -- QUANTUM HARMONIC OSCILLATOR with the Numerov method

   ================================================================

   Units: hbar = m = omega = 1.   V(x) = x^2 / 2

   psi''(x) = -k^2(x) psi(x),  k^2(x) = 2 [E - V(x)] = 2E - x^2

   Exact:  E_n = n + 1/2,   psi_n(x) = (pi^-1/4 / sqrt(2^n n!)) H_n(x) exp(-x^2/2)

   Eigenvalue method: two-sided shooting ("outward + inward" integration)

     \* outward Numerov from x = -L (psi = 0, next point tiny) up to node m+1

     \* inward  Numerov from x = +L (psi = 0, next point tiny) down to node m-1

     \* m = grid node closest to the right classical turning point x_t = sqrt(2E)

       (integrating INTO a classically forbidden region is unstable: the growing

        exponential swamps the decaying one; we therefore always integrate from

        the forbidden region TOWARDS the allowed one)

     \* matching function (discrete Wronskian / Casoratian, has no poles):

           D(E) = psiL[m+1]*psiR(m) - psiL(m)*psiR[m+1]

       D(E) = 0  <=>  the two pieces are proportional  <=>  E is an eigenvalue

     \* eigenvalues bracketed by scanning D(E), refined by bisection,

       labelled by counting nodes of the assembled wavefunction.

   Verification: normalisation (Simpson), overlap with exact psi_n, orthogonality,

                 virial theorem <V> = E/2, Richardson extrapolation.

   Error analysis: discretisation error vs h (order 4), truncation error vs box L,

                   round-off floor for very small h.

   Outputs: tables + p3_wavefunctions.png, p3_convergence.png

   """

   import numpy as np

   from math import factorial

   from numpy.polynomial.hermite import hermval

   import matplotlib

   matplotlib.use("Agg")

   import matplotlib.pyplot as plt

   C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]


   def V(x):

       return 0.5 * x * x


   def simpson(y, h):

       n = len(y) - 1

       assert n % 2 == 0, "Simpson needs an even number of intervals"

       return h / 3.0 \* (y(0) + y[-1] + 4.0 \* y[1:-1:2].sum() + 2.0 \* y[2:-1:2].sum())


   def psi_exact(n, x):

       coef = np.zeros(n + 1); coef(n) = 1.0

       return np.pi * -0.25 / np.sqrt(2.0 * n * factorial(n)) * hermval(x, coef) * np.exp(-x * x / 2)


   def make_grid(L, N):

       x = np.linspace(-L, L, N + 1)

       return x, x(1) - x(0)


   def shoot(E, x, h):

       """Return (D, psi_assembled, m) for trial energy E."""

       N = len(x) - 1

       k2 = 2.0 \* (E - V(x))

       c = 1.0 + h * h * k2 / 12.0

       xt = np.sqrt(max(2.0 \* E, 0.0))                     # right turning point

       m = int(np.clip(np.searchsorted(x, xt), 2, N - 2))

       # outward: 0 .. m+1

       pL = np.zeros(m + 2)

       pL(0), pL(1) = 0.0, 1e-10

       for n in range(1, m + 1):

           pL[n + 1] = ((12.0 - 10.0 \* c(n)) \* pL(n) - c[n - 1] \* pL[n - 1]) / c[n + 1]

       # inward: N .. m-1

       pR = np.zeros(N + 1)

       pR(N), pR[N - 1] = 0.0, 1e-10

       for n in range(N - 1, m - 1, -1):

           pR[n - 1] = ((12.0 - 10.0 \* c(n)) \* pR(n) - c[n + 1] \* pR[n + 1]) / c[n - 1]

       # scale to avoid overflow (positive factors do not change the sign of D)

       sL = np.max(np.abs(pL)); sR = np.max(np.abs(pR[m - 1:]))

       pL /= sL; pR /= sR

       D = pL[m + 1] * pR(m) - pL(m) * pR[m + 1]           # discrete Wronskian

       psi = np.empty(N + 1)

       psi[:m + 1] = pL[:m + 1]

       psi[m + 1:] = pR[m + 1:] \* (pL(m) / pR(m))           # glue at node m

       return D, psi, m


   def count_nodes(psi):

       p = psi[np.abs(psi) > 1e-6 \* np.max(np.abs(psi))]   # ignore numerical tails

       return int(np.sum(p[:-1] \* p[1:] < 0))


   def eigenstates(nmax=5, L=7.0, N=1400, Emax=None, dE=0.05, tol=1e-14):

       x, h = make_grid(L, N)

       Emax = Emax if Emax else nmax + 1.0

       Egrid = np.arange(0.05, Emax, dE)

       Dg = np.array([shoot(E, x, h)(0) for E in Egrid])

       out = []

       for i in np.where(np.sign(Dg[:-1]) != np.sign(Dg[1:]))(0):

           a, b, fa = Egrid(i), Egrid[i + 1], Dg(i)

           while b - a > tol \* max(1.0, a):                # bisection on D(E)

               mid = 0.5 \* (a + b)

               fm = shoot(mid, x, h)(0)

               if np.sign(fm) == np.sign(fa):

                   a, fa = mid, fm

               else:

                   b = mid

           E = 0.5 \* (a + b)

           _, psi, m = shoot(E, x, h)

           psi /= np.sqrt(simpson(psi \* psi, h))           # NORMALISATION

           n = count_nodes(psi)

           ex = psi_exact(n, x)

           if np.dot(psi, ex) < 0:

               psi = -psi

           out.append((n, E, psi))

       return x, h, out


   def slope(h, e):

       return np.polyfit(np.log(h), np.log(e), 1)(0)


   def main():

       print("=" \* 78)

       print("Harmonic oscillator  V = x^2/2, box [-7, 7], N = 1400 (h = 0.01)")

       print("=" \* 78)

       x, h, st = eigenstates(nmax=5)

       print(f"{'n':>2} {'E_numerov':>18} {'E_exact':>6} {'dE':>10} {'norm':>14} "

             f"{'max|psi-ex|':>12} {'<V>':>10} {'E/2':>8}")

       for n, E, psi in st:

           ex = psi_exact(n, x)

           Vexp = simpson(psi * psi * V(x), h)

           print(f"{n:2d} {E:18.12f} {n+0.5:6.1f} {abs(E-n-0.5):10.2e} {simpson(psi\*psi,h):14.12f} "

                 f"{np.max(abs(psi-ex)):12.2e} {Vexp:10.6f} {E/2:8.4f}")

       P = np.array([s(2) for s in st])

       O = np.array([[simpson(P(i) \* P(j), h) for j in range(len(P))] for i in range(len(P))])

       print("max |<psi_i|psi_j> - delta_ij| =", f"{np.max(np.abs(O - np.eye(len(P)))):.2e}")

       # -------------------------------------------- convergence in h (fixed L = 7)

       Ns = [70, 140, 280, 560, 1120, 2240, 4480, 8960]

       hs, errs = [], {0: [], 2: [], 4: []}

       for N in Ns:

           xg, hg, s = eigenstates(nmax=5, L=7.0, N=N)

           hs.append(hg)

           d = {n: E for n, E, _ in s}

           for n in errs:

               errs(n).append(abs(d(n) - (n + 0.5)))

       print("\nEigenvalue error vs step (L = 7):")

       print(f"{'N':>6} {'h':>9}" + "".join(f" {'|dE_'+str(n)+'|':>11} {'ratio':>6}" for n in errs))

       for i, N in enumerate(Ns):

           line = f"{N:6d} {hs(i):9.5f}"

           for n in errs:

               r = errs(n)[i - 1] / errs(n)(i) if i else np.nan

               line += f" {errs(n)(i):11.2e} {r:6.1f}"

           print(line)

       for n in errs:

           print(f"  n={n}: observed order p = {slope(hs[:5], errs(n)[:5]):.2f}")

       # Richardson extrapolation for E_4

       _, _, s1 = eigenstates(L=7.0, N=140); _, _, s2 = eigenstates(L=7.0, N=280)

       E1 = dict((n, E) for n, E, _ in s1)(4); E2 = dict((n, E) for n, E, _ in s2)(4)

       ER = (16 \* E2 - E1) / 15

       print(f"\nRichardson n=4: E(h=0.1)={E1:.10f}  E(h=0.05)={E2:.10f}  E_R={ER:.10f}  err={abs(ER-4.5):.1e}")

       # -------------------------------------------- truncation error vs L (h = 0.005)

       Ls = [3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0]

       errL = {0: [], 2: [], 4: []}

       for L in Ls:

           N = int(round(2 \* L / 0.005)); N += N % 2

           _, _, s = eigenstates(nmax=5, L=L, N=N, Emax=6.0)

           d = {n: E for n, E, _ in s}

           for n in errL:

               errL(n).append(abs(d.get(n, np.nan) - (n + 0.5)))

       print("\nBox-truncation error (h = 0.005):")

       print(f"{'L':>5}" + "".join(f" {'|dE_'+str(n)+'|':>11}" for n in errL))

       for i, L in enumerate(Ls):

           print(f"{L:5.1f}" + "".join(f" {errL(n)(i):11.2e}" for n in errL))

       # -------------------------------------------- figures

       fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))

       xx = np.linspace(-5, 5, 400)

       ax(0).plot(xx, V(xx), color="#888888", lw=1)

       for i, (n, E, psi) in enumerate(st[:5]):

           sel = (x > -5) & (x < 5)

           ax(0).axhline(E, color="#dddddd", lw=.8)

           ax(0).plot(x(sel), E + 0.6 \* psi(sel), color=C(i), lw=2, label=f"n={n}, E={E:.6f}")

           ax(0).plot(x(sel)[::40], E + 0.6 \* psi_exact(n, x(sel)[::40]), "o", ms=3, color="#333333")

       ax(0).set(xlim=(-5, 5), ylim=(0, 7.2), xlabel="x", ylabel=r"$E_n + 0.6\,\psi_n(x)$",

                 title="(a) Normalised eigenfunctions (dots: exact)")

       ax(0).legend(frameon=False, fontsize=7, loc="upper center", ncol=2)

       for i, (n, E, psi) in enumerate(st[:5]):

           ax(1).semilogy(x, np.abs(psi - psi_exact(n, x)) + 1e-18, color=C(i), lw=1.2, label=f"n={n}")

       ax(1).set(xlim=(-7, 7), ylim=(1e-14, 1e-5), xlabel="x", ylabel=r"$|\psi_{num}-\psi_{exact}|$",

                 title="(b) Pointwise error, h = 0.01")

       ax(1).legend(frameon=False, fontsize=7, ncol=5, loc="upper center")

       for a in ax:

           a.spines[["top", "right"]].set_visible(False); a.grid(alpha=.25)

       fig.tight_layout(); fig.savefig("p3_wavefunctions.png", dpi=170)

       fig, ax = plt.subplots(1, 2, figsize=(10, 3.9))

       hs_a = np.array(hs)

       for i, n in enumerate(errs):

           ax(0).loglog(hs_a, errs(n), "o-", color=C(i), lw=2, ms=5, label=f"$E_{n}$")

       ax(0).loglog(hs_a, errs(4)(0) * (hs_a / hs_a(0)) * 4, ":", color="#888888", label=r"$\propto h^4$")

       ax(0).set(xlabel="step h", ylabel=r"$|E_n^{num}-(n+1/2)|$",

                 title="(a) Discretisation error (L = 7)")

       ax(0).legend(frameon=False, fontsize=8)

       for i, n in enumerate(errL):

           ax(1).semilogy(Ls, errL(n), "o-", color=C(i), lw=2, ms=5, label=f"$E_{n}$")

       ax(1).set(xlabel="half-width of box L", ylabel=r"$|E_n^{num}-(n+1/2)|$",

                 title="(b) Truncation error of the box (h = 0.005)")

       ax(1).legend(frameon=False, fontsize=8)

       for a in ax:

           a.spines[["top", "right"]].set_visible(False); a.grid(alpha=.25, which="both")

       fig.tight_layout(); fig.savefig("p3_convergence.png", dpi=170)

       print("\nfigures written: p3_wavefunctions.png, p3_convergence.png")


   if __name__ == "__main__":

       main()

.. _fortran-90-code-2:

Fortran 90 code
---------------

File: ``p3_harmonic_oscillator.f90``

::

   !=======================================================================

   ! Problem 3 -- QUANTUM HARMONIC OSCILLATOR with the Numerov method

   ! Units hbar = m = omega = 1.  V = x^2/2,  exact E_n = n + 1/2

   ! psi'' = -k^2(x) psi ,  k^2 = 2E - x^2

   !

   ! Two-sided shooting: outward from -L, inward from +L, matched at the

   ! node m nearest to the right classical turning point sqrt(2E).

   ! Matching function = discrete Wronskian (no poles):

   !     D(E) = psiL(m+1) psiR(m) - psiL(m) psiR(m+1)

   ! Bracketing by an energy scan, refinement by bisection, labelling by

   ! node counting.  Verification: Simpson normalisation, comparison with

   ! Hermite functions, orthogonality, virial theorem <V> = E/2.

   ! Error analysis: E_n error vs h (order 4), vs box half-width L.

   ! Output : screen tables + p3_states.dat, p3_conv_h.dat, p3_conv_L.dat

   ! Compile: gfortran -O2 -o p3 p3_harmonic_oscillator.f90 && ./p3

   !=======================================================================

   module oscillator

     implicit none

     integer,  parameter :: dp = kind(1.0d0)

     real(dp), parameter :: pi = 3.141592653589793238_dp

     integer,  parameter :: maxst = 10

   contains

     pure elemental function V(x)

       real(dp), intent(in) :: x

       real(dp) :: V

       V = 0.5_dp*x*x

     end function V

     function simpson(y, h, n) result(s)

       integer,  intent(in) :: n

       real(dp), intent(in) :: y(0:n), h

       real(dp) :: s

       s = h/3.0_dp\*( y(0) + y(n) + 4.0_dp\*sum(y(1:n-1:2)) + 2.0_dp\*sum(y(2:n-2:2)) )

     end function simpson

     ! exact normalised eigenfunction via the Hermite recurrence

     function psi_exact(n, x) result(p)

       integer,  intent(in) :: n

       real(dp), intent(in) :: x

       real(dp) :: p, H0, H1, H2, fact

       integer  :: j

       H0 = 1.0_dp; H1 = 2.0_dp\*x; H2 = H0

       if (n == 0) then

          H2 = H0

       else if (n == 1) then

          H2 = H1

       else

          do j = 2, n

             H2 = 2.0_dp*x*H1 - 2.0_dp*(j-1)*H0

             H0 = H1; H1 = H2

          end do

       end if

       fact = 1.0_dp

       do j = 2, n

          fact = fact\*j

       end do

       p = pi*(-0.25_dp)/sqrt(2.0_dp*n*fact)*H2*exp(-x*x/2.0_dp)

     end function psi_exact

     !---------------------------------------------------------------

     ! shooting for trial energy E on grid x(0:N); returns D and the

     ! assembled (unnormalised) wavefunction

     !---------------------------------------------------------------

     subroutine shoot(E, x, h, N, D, psi)

       integer,  intent(in)  :: N

       real(dp), intent(in)  :: E, x(0:N), h

       real(dp), intent(out) :: D, psi(0:N)

       real(dp) :: c(0:N), pL(0:N), pR(0:N), sL, sR

       integer  :: m, j

       c = 1.0_dp + h\*h\*2.0_dp\*(E - V(x))/12.0_dp

       m = 0

       do j = 0, N                                 ! first node >= turning point

          if (x(j) >= sqrt(max(2.0_dp\*E, 0.0_dp))) then

             m = j; exit

          end if

       end do

       m = max(2, min(m, N-2))

       pL = 0.0_dp; pR = 0.0_dp

       pL(0) = 0.0_dp; pL(1) = 1.0d-10             ! outward

       do j = 1, m

          pL(j+1) = ((12.0_dp - 10.0_dp\*c(j))\*pL(j) - c(j-1)\*pL(j-1))/c(j+1)

       end do

       pR(N) = 0.0_dp; pR(N-1) = 1.0d-10           ! inward

       do j = N-1, m, -1

          pR(j-1) = ((12.0_dp - 10.0_dp\*c(j))\*pR(j) - c(j+1)\*pR(j+1))/c(j-1)

       end do

       sL = maxval(abs(pL(0:m+1))); sR = maxval(abs(pR(m-1:N)))

       pL = pL/sL; pR = pR/sR

       D = pL(m+1)*pR(m) - pL(m)*pR(m+1)           ! discrete Wronskian

       psi(0:m)   = pL(0:m)

       psi(m+1:N) = pR(m+1:N)\*(pL(m)/pR(m))

     end subroutine shoot

     integer function nodes(psi, N)

       integer,  intent(in) :: N

       real(dp), intent(in) :: psi(0:N)

       real(dp) :: thr, last

       integer  :: j

       thr = 1.0d-6\*maxval(abs(psi)); nodes = 0; last = 0.0_dp

       do j = 0, N

          if (abs(psi(j)) > thr) then

             if (last\*psi(j) < 0.0_dp) nodes = nodes + 1

             last = psi(j)

          end if

       end do

     end function nodes

     !---------------------------------------------------------------

     ! all eigenstates with E < Emax on [-L,L] with N intervals

     !---------------------------------------------------------------

     subroutine eigenstates(L, N, Emax, nfound, nlab, Eval, states)

       real(dp), intent(in)  :: L, Emax

       integer,  intent(in)  :: N

       integer,  intent(out) :: nfound, nlab(maxst)

       real(dp), intent(out) :: Eval(maxst), states(0:N, maxst)

       real(dp) :: x(0:N), psi(0:N), h, E, Eold, D, Dold, a, b, fa, mid, fm, s, dE

       integer  :: j, nn

       h = 2.0_dp\*L/N; dE = 0.05_dp

       x = [(-L + j\*h, j=0,N)]

       nfound = 0

       Eold = 0.05_dp; call shoot(Eold, x, h, N, Dold, psi)

       E = Eold

       do while (E + dE < Emax)

          E = E + dE

          call shoot(E, x, h, N, D, psi)

          if (sign(1.0_dp,D) /= sign(1.0_dp,Dold)) then

             a = E - dE; b = E; fa = Dold

             do while (b - a > 1.0d-14\*max(1.0_dp, a))   ! bisection

                mid = 0.5_dp\*(a + b)

                call shoot(mid, x, h, N, fm, psi)

                if (sign(1.0_dp,fm) == sign(1.0_dp,fa)) then

                   a = mid; fa = fm

                else

                   b = mid

                end if

             end do

             call shoot(0.5_dp\*(a+b), x, h, N, fm, psi)

             psi = psi/sqrt(simpson(psi\*psi, h, N))      ! normalisation

             nn = nodes(psi, N)

             s = 0.0_dp

             do j = 0, N

                s = s + psi(j)\*psi_exact(nn, x(j))

             end do

             if (s < 0.0_dp) psi = -psi

             nfound = nfound + 1

             nlab(nfound) = nn; Eval(nfound) = 0.5_dp\*(a+b); states(:,nfound) = psi

          end if

          Dold = D

       end do

     end subroutine eigenstates

     function order(h, e, m) result(p)

       integer,  intent(in) :: m

       real(dp), intent(in) :: h(m), e(m)

       real(dp) :: p, lx(m), ly(m)

       lx = log(h); ly = log(e)

       p = (m*sum(lx*ly) - sum(lx)*sum(ly)) / (m*sum(lx*lx) - sum(lx)*2)

     end function order

     real(dp) function Efor(nwant, nfound, nlab, Eval)

       integer,  intent(in) :: nwant, nfound, nlab(maxst)

       real(dp), intent(in) :: Eval(maxst)

       integer :: j

       Efor = huge(1.0_dp)

       do j = 1, nfound

          if (nlab(j) == nwant) Efor = Eval(j)

       end do

     end function Efor

   end module oscillator

   program harmonic_oscillator

     use oscillator

     implicit none

     integer, parameter :: NL = 1400, nh = 8, nLs = 8

     integer  :: Ns(nh) = [70, 140, 280, 560, 1120, 2240, 4480, 8960]

     real(dp) :: Ls(nLs) = [3.0_dp, 3.5_dp, 4.0_dp, 4.5_dp, 5.0_dp, 5.5_dp, 6.0_dp, 7.0_dp]

     integer  :: wanted(3) = [0, 2, 4]

     real(dp), allocatable :: st(:,:), x(:)

     real(dp) :: Eval(maxst), h, Vexp, ex, maxerr, hs(nh), errs(3,nh), errL(3,nLs), omax, ov

     real(dp) :: L, E1, E2, ER

     integer  :: nlab(maxst), nf, i, j, q, N

     L = 7.0_dp; h = 2.0_dp\*L/NL

     allocate(st(0:NL, maxst), x(0:NL))

     x = [(-L + j\*h, j=0,NL)]

     call eigenstates(L, NL, 6.0_dp, nf, nlab, Eval, st)

     print '(a)', repeat('=',78)

     print '(a)', 'Harmonic oscillator  V = x^2/2, box [-7, 7], N = 1400 (h = 0.01)'

     print '(a)', repeat('=',78)

     print '(a2,a18,a8,a11,a16,a13,a11,a9)', 'n', 'E_numerov', 'E_exact', 'dE', 'norm', &

          'max|psi-ex|', '<V>', 'E/2'

     open(10, file='p3_states.dat', status='replace')

     do i = 1, nf

        maxerr = 0.0_dp

        do j = 0, NL

           ex = psi_exact(nlab(i), x(j)); maxerr = max(maxerr, abs(st(j,i) - ex))

        end do

        Vexp = simpson(st(:,i)*2*V(x), h, NL)

        print '(i2,f18.12,f8.1,es11.2,f16.12,es13.2,f11.6,f9.4)', nlab(i), Eval(i), nlab(i)+0.5_dp, &

             abs(Eval(i) - nlab(i) - 0.5_dp), simpson(st(:,i)\*2, h, NL), maxerr, Vexp, Eval(i)/2

     end do

     do j = 0, NL

        write(10,'(7es16.7)') x(j), st(j,1:nf)

     end do

     close(10)

     omax = 0.0_dp

     do i = 1, nf

        do q = 1, nf

           ov = simpson(st(:,i)\*st(:,q), h, NL)

           if (i == q) ov = ov - 1.0_dp

           omax = max(omax, abs(ov))

        end do

     end do

     print '(a,es9.2)', 'max |<psi_i|psi_j> - delta_ij| = ', omax

     deallocate(st, x)

     ! ---------------- convergence in h

     open(11, file='p3_conv_h.dat', status='replace')

     print '(/a)', 'Eigenvalue error vs step (L = 7):'

     print '(a6,a9,3a12)', 'N', 'h', '|dE_0|', '|dE_2|', '|dE_4|'

     do i = 1, nh

        N = Ns(i); hs(i) = 2.0_dp\*L/N

        allocate(st(0:N, maxst))

        call eigenstates(L, N, 6.0_dp, nf, nlab, Eval, st)

        do q = 1, 3

           errs(q,i) = abs(Efor(wanted(q), nf, nlab, Eval) - wanted(q) - 0.5_dp)

        end do

        print '(i6,f9.5,3es12.2)', N, hs(i), errs(:,i)

        write(11,'(4es16.7)') hs(i), errs(:,i)

        deallocate(st)

     end do

     close(11)

     print '(a,3f6.2)', 'observed order p (n=0,2,4): ', (order(hs(1:5), errs(q,1:5), 5), q=1,3)

     allocate(st(0:280, maxst))

     call eigenstates(L, 140, 6.0_dp, nf, nlab, Eval, st(0:140,:))

     E1 = Efor(4, nf, nlab, Eval)

     call eigenstates(L, 280, 6.0_dp, nf, nlab, Eval, st)

     E2 = Efor(4, nf, nlab, Eval)

     ER = (16.0_dp\*E2 - E1)/15.0_dp

     print '(/a,f13.10,a,f13.10,a,f13.10,a,es8.1)', 'Richardson n=4: E(0.1)=', E1, '  E(0.05)=', E2, &

          '  E_R=', ER, '  err=', abs(ER - 4.5_dp)

     deallocate(st)

     ! ---------------- truncation error vs L

     open(12, file='p3_conv_L.dat', status='replace')

     print '(/a)', 'Box-truncation error (h = 0.005):'

     print '(a5,3a12)', 'L', '|dE_0|', '|dE_2|', '|dE_4|'

     do i = 1, nLs

        N = nint(2.0_dp\*Ls(i)/0.005_dp); N = N + mod(N,2)

        allocate(st(0:N, maxst))

        call eigenstates(Ls(i), N, 6.0_dp, nf, nlab, Eval, st)

        do q = 1, 3

           errL(q,i) = abs(Efor(wanted(q), nf, nlab, Eval) - wanted(q) - 0.5_dp)

        end do

        print '(f5.1,3es12.2)', Ls(i), errL(:,i)

        write(12,'(4es16.7)') Ls(i), errL(:,i)

        deallocate(st)

     end do

     close(12)

   end program harmonic_oscillator

.. _results-normalisation-and-verification-2:

Results, normalisation and verification
---------------------------------------

Box :math:`\lbrack - 7,7\rbrack`, :math:`N = 1400` (:math:`h = 0.01`):

.. code-block:: text

.. code-block:: text

   +-------+----------------
   +-----------+------------
   +----------------+-----------
   +----------+----------+


| *n*

| *Eₙ Numerov*

| *exact*

| *\|ΔE\|*

| *∫ψ²dx*

| \*max|ψ −

| *⟨V⟩*

| *Eₙ/2*

|
 

|  

|  

|  

|  

|  

| ψₑₓ\|\*

|  

|  

|

.. code-block:: text

   +=======+================+===========+============+================+===========+==========+==========+


| 0

| 0.499999999961

| 0.5

| 3.9e-11

| 1.000000000000

| 7.1e-11

| 0.250000

| 0.2500

|

.. code-block:: text

   +-------+----------------
   +-----------+------------
   +----------------+-----------
   +----------+----------+


| 1

| 1.499999999727

| 1.5

| 2.7e-10

| 1.000000000000

| 2.4e-10

| 0.750000

| 0.7500

|

.. code-block:: text

   +-------+----------------
   +-----------+------------
   +----------------+-----------
   +----------+----------+


| 2

| 2.499999999023

| 2.5

| 9.8e-10

| 1.000000000000

| 1.2e-09

| 1.250000

| 1.2500

|

.. code-block:: text

   +-------+----------------
   +-----------+------------
   +----------------+-----------
   +----------+----------+


| 3

| 3.499999997539

| 3.5

| 2.5e-09

| 1.000000000000

| 6.6e-09

| 1.750000

| 1.7500

|

.. code-block:: text

   +-------+----------------
   +-----------+------------
   +----------------+-----------
   +----------+----------+


| 4

| 4.499999994962

| 4.5

| 5.0e-09

| 1.000000000000

| 3.2e-08

| 2.250000

| 2.2500

|

.. code-block:: text

   +-------+----------------
   +-----------+------------
   +----------------+-----------
   +----------+----------+


| 5

| 5.499999990976

| 5.5

| 9.0e-09

| 1.000000000000

| 1.3e-07

| 2.750000

| 2.7500

|

.. code-block:: text

   +-------+----------------
   +-----------+------------
   +----------------+-----------
   +----------+----------+


All checks pass: the energies agree with :math:`n + \frac{1}{2}` to 8–10
digits, every state is normalised, the largest deviation of the overlap
matrix from the identity is :math:`3 \times 10^{- 13}`, each state has
the right number of nodes, and the virial theorem
:math:`\langle V\rangle = E_{n}/2` is satisfied to six printed digits.

.. figure:: media/image14.png

.. _error-analysis-and-convergence-2:  Error analysis and convergence

Three error sources are separated.

*(a) Discretisation error* (vary :math:`h` at fixed :math:`L = 7`):

.. code-block:: text

.. code-block:: text

   +-------+-----------
   +-------------+-----------
   +-------------+-----------
   +-------------+-----------+


| *N*

| *h*

| *\|ΔE₀\|*

| *ratio*

| *\|ΔE₂\|*

| *ratio*

| *\|ΔE₄\|*

| *ratio*

|

.. code-block:: text

   +=======+===========+=============+===========+=============+===========+=============+===========+


| 70

| 0.2

| 6.28e-06

| —

| 1.58e-04

| —

| 8.18e-04

| —

|

.. code-block:: text

   +-------+-----------
   +-------------+-----------
   +-------------+-----------
   +-------------+-----------+


| 140

| 0.1

| 3.91e-07

| 16.1

| 9.79e-06

| 16.1

| 5.06e-05

| 16.2

|

.. code-block:: text

   +-------+-----------
   +-------------+-----------
   +-------------+-----------
   +-------------+-----------+


| 280

| 0.05

| 2.44e-08

| 16.0

| 6.11e-07

| 16.0

| 3.15e-06

| 16.0

|

.. code-block:: text

   +-------+-----------
   +-------------+-----------
   +-------------+-----------
   +-------------+-----------+


| 560

| 0.025

| 1.53e-09

| 16.0

| 3.82e-08

| 16.0

| 1.97e-07

| 16.0

|

.. code-block:: text

   +-------+-----------
   +-------------+-----------
   +-------------+-----------
   +-------------+-----------+


| 1120

| 0.0125

| 9.57e-11

| 15.9

| 2.38e-09

| 16.0

| 1.23e-08

| 16.0

|

.. code-block:: text

   +-------+-----------
   +-------------+-----------
   +-------------+-----------
   +-------------+-----------+


| 2240

| 0.00625

| 6.20e-12

| 15.4

| 1.50e-10

| 15.9

| 7.69e-10

| 16.0

|

.. code-block:: text

   +-------+-----------
   +-------------+-----------
   +-------------+-----------
   +-------------+-----------+


| 4480

| 0.003125

| 3.42e-12

| 1.8

| 1.16e-11

| 12.9

| 4.83e-11

| 15.9

|

.. code-block:: text

   +-------+-----------
   +-------------+-----------
   +-------------+-----------
   +-------------+-----------+


| 8960

| 0.0015625

| 6.02e-12

| 0.6

| 6.95e-12

| 1.7

| 5.45e-12

| 8.9

|

.. code-block:: text

   +-------+-----------
   +-------------+-----------
   +-------------+-----------
   +-------------+-----------+


The ratio 16 (order :math:`p = 4.00` for all three states) holds over
five halvings; then the round-off floor
(:math:`\sim 5 \times 10^{- 12}`) is reached.

*(b) Truncation (box-size) error* (vary :math:`L` at fixed
:math:`h = 0.005`): replacing :math:`\psi( \pm \infty) = 0` by
:math:`\psi( \pm L) = 0` raises the energy by an amount proportional to
:math:`\left| \psi_{n}(L) \right|^{2} \sim e^{- L^{2}}`.

.. code-block:: text

.. code-block:: text

   +----------+-------------------
   +-------------------+-------------------+


| *L*

| *\|ΔE₀\|*

| *\|ΔE₂\|*

| *\|ΔE₄\|*

|

.. code-block:: text

   +==========+===================+===================+===================+


| 3.0

| 3.9e-04

| 4.1e-02

| 4.5e-01

|

.. code-block:: text

   +----------+-------------------
   +-------------------+-------------------+


| 4.0

| 4.9e-07

| 2.0e-04

| 9.6e-03

|

.. code-block:: text

   +----------+-------------------
   +-------------------+-------------------+


| 5.0

| 7.5e-11

| 8.4e-08

| 1.3e-05

|

.. code-block:: text

   +----------+-------------------
   +-------------------+-------------------+


| 6.0

| 1.9e-12

| 5.6e-11

| 9.7e-10

|

.. code-block:: text

   +----------+-------------------
   +-------------------+-------------------+


| 7.0

| 2.7e-12

| 6.2e-11

| 3.2e-10

|

.. code-block:: text

   +----------+-------------------
   +-------------------+-------------------+


Higher states extend further (:math:`x_{t} = \sqrt{2n + 1}`) and need a
larger box. Rule: choose :math:`L` a few units beyond the outermost
turning point of the highest state required. Beyond :math:`L \approx 6`
the remaining error is the discretisation error of panel (a).

*(c) Round-off error* — visible as the floor in panel (a).

*Richardson extrapolation* for :math:`E_{4}`:
:math:`E(h = 0.1) = 4.4999494339`, :math:`E(h = 0.05) = 4.4999968479`,
giving :math:`E_{R} = 4.5000000088` (error :math:`9 \times 10^{- 9}`
instead of :math:`3 \times 10^{- 6}`).

.. figure:: media/image15.png

   Problem 3, convergence. (a) Error of :math:`E_{0},E_{2},E_{4}` versus    step: slope 4 down to the round-off floor. (b) Error versus box    half-width: the Gaussian decay of the boundary error.
