Part II — Problem 1: The free particle
======================================

Physics and analytical solution
-------------------------------

For :math:`V(x) = 0` the Schrödinger equation is
:math:`\psi'' = - k^{2}\psi` with :math:`k = \sqrt{2E}`. Its general
solution is

.. math:: \psi(x) = Ae^{ikx} + Be^{- ikx} = C\sin kx + D\cos kx,\quad\quad E = \frac{k^{2}}{2}.

Two separate questions are studied.

**Part A — the unbounded free particle (initial-value problem).** With
:math:`\psi(0) = 0` and a chosen :math:`k` the exact solution is
:math:`\psi(x) = sinkx` (amplitude fixed to 1). Such a state is **not
normalisable** on the whole real line:
:math:`\int_{- \infty}^{\infty}|\psi|^{2}dx = \infty`. Continuum states
are normalised either to a delta function,
:math:`\langle k|k'\rangle = \delta(k - k')`, or by confining the
particle to a large box. Part A therefore tests only the *accuracy* of
the integration.

**Part B — free particle in a box** :math:`\lbrack 0,L\rbrack`
**(eigenvalue problem).** Imposing :math:`\psi(0) = \psi(L) = 0`
(infinite walls) quantises :math:`k`:

.. math:: k_{n} = \frac{n\pi}{L},\quad\quad E_{n} = \frac{n^{2}\pi^{2}}{2L^{2}},\quad\quad\psi_{n}(x) = \sqrt{\frac{2}{L}}\,\sin\frac{n\pi x}{L},\quad\quad n = 1,2,3,\ldots

These functions are normalised, :math:`\int_{0}^{L}\psi_{n}^{2}dx = 1`,
and orthogonal. We use :math:`L = 1`, so
:math:`E_{1} = \pi^{2}/2 = 4.934802200545\ldots`

Numerical scheme
----------------

- Grid: :math:`x_{j} = jh`, :math:`h = L/N`, :math:`j = 0,\ldots,N`;
  :math:`k_{j}^{2} = 2E` (constant).
- **Part A.** Starting values :math:`\psi_{0} = 0` and either the exact
  :math:`\psi_{1} = sinkh` or the Taylor approximation
  :math:`\psi_{1} = kh` (error :math:`k^{3}h^{3}/6`). Integrate forward
  to :math:`X = 10` and record
  :math:`\max_{j}\left| \psi_{j} - sinkx_{j} \right|` for
  :math:`N = 25\ldots 3200`.
- **Part B.** For a trial :math:`E`: :math:`\psi_{0} = 0`,
  :math:`\psi_{1} = \eta` (any small number — the scale is irrelevant),
  integrate to :math:`x_{N} = L`. The eigenvalue condition is

.. math:: F(E) \equiv \psi_{N}(E) = 0.

- Scan :math:`E` to find a sign change of :math:`F`, refine by bisection
  to relative tolerance :math:`10^{- 13}`, integrate once more at the
  converged :math:`E`, normalise with Simpson, fix the arbitrary sign,
  and compare with the exact :math:`\psi_{n}`.

Logic chart
-----------

.. figure:: media/image5.png
   :width: 3.20833in

   Logic chart of the free-particle program (Part B, eigenvalue search;    Part A is the integrator of Part I called with exact or Taylor start    values).

Python 3 code
-------------

File: ``p1_free_particle.py``

::

   #!/usr/bin/env python3
   """
   Problem 1 -- FREE PARTICLE solved with the Numerov method
   ==========================================================
   Units: hbar = m = 1  ->  psi''(x) = -k^2(x) psi(x),  k^2(x) = 2 [E - V(x)],  V = 0

   Part A  (initial-value problem, unbounded free particle)
           psi(0) = 0, energy E = k^2/2 given  ->  exact solution psi(x) = sin(kx).
           We integrate with Numerov and measure the global error vs. step h.
           We also show the "starting-value fault": using a Taylor start
           psi(h) = k h (instead of the exact sin(kh)) degrades the global order.

   Part B  (free particle confined to a box [0, L] -- hard walls)
           A free particle is NOT normalisable on the whole real line (plane waves),
           so to perform a normalisation check we confine it:
           psi(0) = psi(L) = 0,  E_n = n^2 pi^2 / (2 L^2),  psi_n = sqrt(2/L) sin(n pi x / L).
           Eigenvalues are found by shooting + bisection, eigenfunctions are
           normalised with Simpson's rule and compared with the analytic ones.

   Outputs: printed tables + figures  p1_wavefunctions.png, p1_convergence.png
   """
   import numpy as np
   import matplotlib
   matplotlib.use("Agg")
   import matplotlib.pyplot as plt

   C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]   # fixed series colours


   # ---------------------------------------------------------------- Numerov core
   def numerov(k2, psi0, psi1, h):
       """Integrate psi'' = -k2(x) psi on a uniform grid.
       k2   : array of k^2 at every grid point
       psi0, psi1 : two starting values
       Returns psi on the whole grid.
         psi_{n+1} (1 + h^2 k2_{n+1}/12) = 2 psi_n (1 - 5 h^2 k2_n/12)
                                          - psi_{n-1} (1 + h^2 k2_{n-1}/12)
       """
       N = len(k2)
       c = 1.0 + h * h * k2 / 12.0                 # Numerov weights
       psi = np.zeros(N, dtype=np.result_type(psi0, psi1, float))
       psi[0], psi[1] = psi0, psi1
       for n in range(1, N - 1):
           psi[n + 1] = ((12.0 - 10.0 * c[n]) * psi[n] - c[n - 1] * psi[n - 1]) / c[n + 1]
       return psi


   def simpson(y, h):
       """Composite Simpson rule (needs an even number of intervals)."""
       n = len(y) - 1
       if n % 2:
           raise ValueError("Simpson needs an even number of intervals")
       return h / 3.0 * (y[0] + y[-1] + 4.0 * y[1:-1:2].sum() + 2.0 * y[2:-1:2].sum())


   # ---------------------------------------------------------------- Part A
   def part_A(k=2.0, X=10.0, N=200, exact_start=True):
       h = X / N
       x = np.linspace(0.0, X, N + 1)
       k2 = np.full_like(x, k * k)                        # V = 0
       psi1 = np.sin(k * h) if exact_start else k * h     # starting value
       psi = numerov(k2, 0.0, psi1, h)
       err = np.max(np.abs(psi - np.sin(k * x)))
       return x, psi, err


   # ---------------------------------------------------------------- Part B
   def shoot_box(E, L, N):
       h = L / N
       k2 = np.full(N + 1, 2.0 * E)
       psi = numerov(k2, 0.0, 1e-3 * h, h)                # psi(0)=0, small slope
       return psi


   def box_eigen(n, L=1.0, N=200, tol=1e-13):
       """n-th eigenvalue (n = 1,2,..): bracket by scanning psi(L), then bisection."""
       Eexact = (n * np.pi / L) ** 2 / 2.0
       # bracket: scan an interval around the estimate (generic scan works too)
       Ea, Eb = 0.5 * Eexact * (1 - 1 / n) + 1e-3, Eexact * (1 + 1.0 / n)
       grid = np.linspace(Ea, Eb, 200)
       f = np.array([shoot_box(E, L, N)[-1] for E in grid])
       i = np.where(np.sign(f[:-1]) != np.sign(f[1:]))[0]
       # pick the root closest to the estimate (the n-th one)
       j = i[np.argmin(np.abs(grid[i] - Eexact))]
       a, b, fa = grid[j], grid[j + 1], f[j]
       while b - a > tol * max(1.0, abs(a)):
           m = 0.5 * (a + b)
           fm = shoot_box(m, L, N)[-1]
           if np.sign(fm) == np.sign(fa):
               a, fa = m, fm
           else:
               b = m
       E = 0.5 * (a + b)
       psi = shoot_box(E, L, N)
       h = L / N
       psi /= np.sqrt(simpson(psi ** 2, h))               # NORMALISATION
       x = np.linspace(0, L, N + 1)
       exact = np.sqrt(2 / L) * np.sin(n * np.pi * x / L)
       if np.dot(psi, exact) < 0:
           psi = -psi                                     # fix arbitrary sign
       return E, Eexact, x, psi, exact


   def slope(h, e):
       p = np.polyfit(np.log(h), np.log(e), 1)
       return p[0]


   def main():
       print("=" * 70)
       print("PART A : free particle, psi(0)=0, k = 2, exact solution sin(kx)")
       print("=" * 70)
       Ns = [25, 50, 100, 200, 400, 800, 1600, 3200]
       hA, eA, eT = [], [], []
       print(f"{'N':>6} {'h':>10} {'err(exact start)':>18} {'ratio':>7} {'err(Taylor start)':>18} {'ratio':>7}")
       for i, N in enumerate(Ns):
           _, _, e1 = part_A(N=N, exact_start=True)
           _, _, e2 = part_A(N=N, exact_start=False)
           r1 = eA[-1] / e1 if eA else np.nan
           r2 = eT[-1] / e2 if eT else np.nan
           hA.append(10.0 / N); eA.append(e1); eT.append(e2)
           print(f"{N:6d} {10.0/N:10.5f} {e1:18.3e} {r1:7.2f} {e2:18.3e} {r2:7.2f}")
       print(f"observed order (exact start)  p = {slope(hA, eA):.2f}   (theory 4)")
       print(f"observed order (Taylor start) p = {slope(hA, eT):.2f}   (theory 2: start error O(h^3) / h)")

       print("\n" + "=" * 70)
       print("PART B : free particle in a box L = 1  (E_n = n^2 pi^2 / 2)")
       print("=" * 70)
       print(f"{'n':>3} {'E_numerov':>18} {'E_exact':>18} {'rel.err':>11} {'norm':>14} {'max|psi-exact|':>15}")
       states = {}
       for n in (1, 2, 3, 4):
           E, Ex, x, psi, ex = box_eigen(n, N=200)
           states[n] = (x, psi, ex)
           print(f"{n:3d} {E:18.12f} {Ex:18.12f} {abs(E-Ex)/Ex:11.3e} "
                 f"{simpson(psi**2, x[1]-x[0]):14.12f} {np.max(abs(psi-ex)):15.3e}")
       # orthogonality check
       O = np.array([[simpson(states[i][1] * states[j][1], states[1][0][1]) for j in (1, 2, 3, 4)]
                     for i in (1, 2, 3, 4)])
       print("overlap matrix <psi_i|psi_j>  (should be identity):")
       print(np.array2string(O, precision=2, suppress_small=False, formatter={'float': lambda v: f"{v: .1e}"}))

       print("\nConvergence of the eigenvalues in the box:")
       NsB = [20, 40, 80, 160, 320, 640, 1280]
       hB = [1.0 / N for N in NsB]
       errB = {}
       for n in (1, 2, 3):
           errB[n] = []
           for N in NsB:
               E, Ex, *_ = box_eigen(n, N=N)
               errB[n].append(abs(E - Ex) / Ex)
           print(f"  n={n}: rel. errors", " ".join(f"{e:.2e}" for e in errB[n]),
                 f"-> order {slope(hB[:5], errB[n][:5]):.2f}")

       # Richardson extrapolation of E_1 (error ~ h^4)
       E_h = box_eigen(1, N=40)[0]
       E_h2 = box_eigen(1, N=80)[0]
       E_R = (16 * E_h2 - E_h) / 15
       print(f"\nRichardson (n=1): E(h)={E_h:.12f} E(h/2)={E_h2:.12f} "
             f"E_R={E_R:.12f}  exact={np.pi**2/2:.12f}  err_R={abs(E_R-np.pi**2/2):.2e}")

       # ------------------------------------------------------------ figures
       fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
       x, psi, _ = part_A(N=100)
       xe = np.linspace(0, 10, 1000)
       ax[0].plot(xe, np.sin(2 * xe), color="#888888", lw=1, label="exact  sin(kx)")
       ax[0].plot(x[::3], psi[::3], "o", ms=4, color=C[0], label="Numerov (N=100)")
       ax[0].set(xlabel="x", ylabel=r"$\psi(x)$", title="(a) Free particle, k = 2")
       ax[0].legend(frameon=False, fontsize=8, loc="lower left")
       for i, n in enumerate((1, 2, 3, 4)):
           x, psi, ex = states[n]
           ax[1].plot(x, ex, color="#888888", lw=1)
           ax[1].plot(x[::8], psi[::8], "o", ms=3.5, color=C[i], label=f"n={n}")
       ax[1].set(xlabel="x", ylabel=r"$\psi_n(x)$", title="(b) Free particle in a box (normalised)")
       ax[1].legend(frameon=False, fontsize=8, ncol=4, loc="lower center")
       for a in ax:
           a.spines[["top", "right"]].set_visible(False); a.grid(alpha=.25)
       fig.tight_layout(); fig.savefig("p1_wavefunctions.png", dpi=170)

       fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
       ax[0].loglog(hA, eA, "o-", color=C[0], lw=2, label="exact start  sin(kh)")
       ax[0].loglog(hA, eT, "s-", color=C[1], lw=2, label="Taylor start  kh")
       h = np.array(hA)
       ax[0].loglog(h, eA[0] * (h / h[0]) ** 4, "--", color="#888888", lw=1, label=r"$\propto h^4$")
       ax[0].loglog(h, eT[0] * (h / h[0]) ** 2, ":", color="#888888", lw=1, label=r"$\propto h^2$")
       ax[0].set(xlabel="step h", ylabel=r"max $|\psi-\psi_{exact}|$", title="(a) Global error, free particle")
       ax[0].legend(frameon=False, fontsize=8)
       for i, n in enumerate((1, 2, 3)):
           ax[1].loglog(hB, errB[n], "o-", color=C[i], lw=2, label=f"E_{n}")
       hb = np.array(hB)
       ax[1].loglog(hb, errB[1][0] * (hb / hb[0]) ** 4, "--", color="#888888", lw=1, label=r"$\propto h^4$")
       ax[1].set(xlabel="step h", ylabel="relative error of $E_n$", title="(b) Eigenvalue convergence, box")
       ax[1].legend(frameon=False, fontsize=8)
       for a in ax:
           a.spines[["top", "right"]].set_visible(False); a.grid(alpha=.25, which="both")
       fig.tight_layout(); fig.savefig("p1_convergence.png", dpi=170)
       print("\nfigures written: p1_wavefunctions.png, p1_convergence.png")


   if __name__ == "__main__":
       main()

Fortran 90 code
---------------

File: ``p1_free_particle.f90``

::

   !=======================================================================
   ! Problem 1 -- FREE PARTICLE solved with the Numerov method (Fortran 90)
   ! Units hbar = m = 1 :  psi'' = -k^2 psi ,  k^2 = 2(E - V),  V = 0
   !
   ! Part A : initial-value problem psi(0)=0, k=2  -> exact psi = sin(kx)
   !          global error vs h, exact start vs Taylor start psi(h)=kh
   ! Part B : free particle in a box [0,L], psi(0)=psi(L)=0
   !          shooting + bisection, Simpson normalisation, comparison with
   !          sqrt(2/L) sin(n pi x/L), convergence of E_n,  Richardson
   ! Output : screen tables + p1_partA.dat, p1_partB.dat, p1_states.dat
   ! Compile: gfortran -O2 -o p1 p1_free_particle.f90 && ./p1
   !=======================================================================
   module numerov_tools
     implicit none
     integer, parameter :: dp = kind(1.0d0)
     real(dp), parameter :: pi = 3.141592653589793238_dp
   contains
     !---------------------------------------------------------------
     ! Numerov recursion, forward direction, real wavefunction
     ! psi(n+1) c(n+1) = (12 - 10 c(n)) psi(n) - c(n-1) psi(n-1),
     ! c = 1 + h^2 k2 / 12
     !---------------------------------------------------------------
     subroutine numerov(k2, psi, h, n)
       integer,  intent(in)    :: n
       real(dp), intent(in)    :: k2(0:n), h
       real(dp), intent(inout) :: psi(0:n)       ! psi(0), psi(1) given on entry
       real(dp) :: c(0:n)
       integer  :: i
       c = 1.0_dp + h*h*k2/12.0_dp
       do i = 1, n-1
          psi(i+1) = ((12.0_dp - 10.0_dp*c(i))*psi(i) - c(i-1)*psi(i-1)) / c(i+1)
       end do
     end subroutine numerov

     !---------------------------------------------------------------
     ! composite Simpson rule on 0..n (n even)
     !---------------------------------------------------------------
     function simpson(y, h, n) result(s)
       integer,  intent(in) :: n
       real(dp), intent(in) :: y(0:n), h
       real(dp) :: s
       s = h/3.0_dp*( y(0) + y(n) + 4.0_dp*sum(y(1:n-1:2)) + 2.0_dp*sum(y(2:n-2:2)) )
     end function simpson

     !---------------------------------------------------------------
     ! least-squares slope of log(e) vs log(h)  -> observed order
     !---------------------------------------------------------------
     function order(h, e, m) result(p)
       integer,  intent(in) :: m
       real(dp), intent(in) :: h(m), e(m)
       real(dp) :: p, lx(m), ly(m)
       lx = log(h); ly = log(e)
       p = (m*sum(lx*ly) - sum(lx)*sum(ly)) / (m*sum(lx*lx) - sum(lx)**2)
     end function order
   end module numerov_tools

   module box_problem
     use numerov_tools
     implicit none
   contains
     ! value of psi(L) for trial energy E
     function shoot_box(E, L, n) result(f)
       real(dp), intent(in) :: E, L
       integer,  intent(in) :: n
       real(dp) :: f, h, k2(0:n), psi(0:n)
       h = L/n
       k2 = 2.0_dp*E
       psi(0) = 0.0_dp; psi(1) = 1.0d-3*h
       call numerov(k2, psi, h, n)
       f = psi(n)
     end function shoot_box

     ! n-th eigenvalue + normalised eigenfunction
     subroutine box_eigen(nst, L, n, E, psi)
       integer,  intent(in)  :: nst, n
       real(dp), intent(in)  :: L
       real(dp), intent(out) :: E, psi(0:n)
       real(dp) :: Eex, Ea, Eb, a, b, fa, fb, fm, m, best, h, k2(0:n)
       integer  :: i, nscan = 200
       Eex = (nst*pi/L)**2/2.0_dp
       Ea = 0.5_dp*Eex*(1.0_dp - 1.0_dp/nst) + 1.0d-3
       Eb = Eex*(1.0_dp + 1.0_dp/nst)
       best = huge(1.0_dp)
       fa = shoot_box(Ea, L, n)
       do i = 1, nscan                      ! bracket: sign change nearest Eex
          b  = Ea + (Eb - Ea)*i/nscan
          fb = shoot_box(b, L, n)
          a  = Ea + (Eb - Ea)*(i-1)/nscan
          if (sign(1.0_dp,fa) /= sign(1.0_dp,fb)) then
             if (abs(a - Eex) < best) then
                best = abs(a - Eex); E = a
             end if
          end if
          fa = fb
       end do
       a = E; b = E + (Eb - Ea)/nscan; fa = shoot_box(a, L, n)
       do while (b - a > 1.0d-13*max(1.0_dp, abs(a)))      ! bisection
          m = 0.5_dp*(a + b); fm = shoot_box(m, L, n)
          if (sign(1.0_dp,fm) == sign(1.0_dp,fa)) then
             a = m; fa = fm
          else
             b = m
          end if
       end do
       E = 0.5_dp*(a + b)
       h = L/n; k2 = 2.0_dp*E
       psi(0) = 0.0_dp; psi(1) = 1.0d-3*h
       call numerov(k2, psi, h, n)
       psi = psi/sqrt(simpson(psi**2, h, n))               ! normalisation
       if (sum(psi*sin(nst*pi*[(i*h, i=0,n)]/L)) < 0.0_dp) psi = -psi
     end subroutine box_eigen
   end module box_problem

   program free_particle
     use numerov_tools
     use box_problem
     implicit none
     integer, parameter :: nA = 8, nB = 7
     integer  :: NsA(nA) = [25, 50, 100, 200, 400, 800, 1600, 3200]
     integer  :: NsB(nB) = [20, 40, 80, 160, 320, 640, 1280]
     real(dp) :: hA(nA), eA(nA), eT(nA), hB(nB), eB(3, nB)
     real(dp), allocatable :: x(:), psi(:), k2(:), ex(:), st(:,:)
     real(dp) :: k, X0, h, E, Eex, Eh, Eh2, ER
     integer  :: i, j, ng, s
     character(len=*), parameter :: fmtA = '(i6,f10.5,es18.3,f8.2,es18.3,f8.2)'

     !------------------------------ PART A
     k = 2.0_dp; X0 = 10.0_dp
     print '(a)', repeat('=',70)
     print '(a)', 'PART A : free particle, psi(0)=0, k = 2, exact solution sin(kx)'
     print '(a)', repeat('=',70)
     print '(a6,a10,a18,a8,a18,a8)', 'N', 'h', 'err(exact start)', 'ratio', 'err(Taylor start)', 'ratio'
     open(10, file='p1_partA.dat', status='replace')
     do i = 1, nA
        ng = NsA(i); h = X0/ng
        allocate(x(0:ng), psi(0:ng), k2(0:ng))
        x = [(j*h, j=0,ng)]; k2 = k*k
        psi(0) = 0.0_dp; psi(1) = sin(k*h)        ! exact start
        call numerov(k2, psi, h, ng)
        eA(i) = maxval(abs(psi - sin(k*x)))
        psi(0) = 0.0_dp; psi(1) = k*h             ! Taylor start
        call numerov(k2, psi, h, ng)
        eT(i) = maxval(abs(psi - sin(k*x)))
        hA(i) = h
        if (i == 1) then
           print fmtA, ng, h, eA(i), 0.0, eT(i), 0.0
        else
           print fmtA, ng, h, eA(i), eA(i-1)/eA(i), eT(i), eT(i-1)/eT(i)
        end if
        write(10,'(3es16.7)') h, eA(i), eT(i)
        deallocate(x, psi, k2)
     end do
     close(10)
     print '(a,f6.2,a)', 'observed order (exact start)  p = ', order(hA, eA, nA), '  (theory 4)'
     print '(a,f6.2,a)', 'observed order (Taylor start) p = ', order(hA, eT, nA), '  (theory 2)'

     !------------------------------ PART B
     print '(/a)', repeat('=',70)
     print '(a)', 'PART B : free particle in a box L = 1  (E_n = n^2 pi^2 / 2)'
     print '(a)', repeat('=',70)
     print '(a3,a18,a18,a11,a16,a15)', 'n', 'E_numerov', 'E_exact', 'rel.err', 'norm', 'max|psi-ex|'
     ng = 200; h = 1.0_dp/ng
     allocate(x(0:ng), psi(0:ng), ex(0:ng), st(0:ng,4))
     x = [(j*h, j=0,ng)]
     do s = 1, 4
        call box_eigen(s, 1.0_dp, ng, E, psi)
        Eex = (s*pi)**2/2.0_dp
        ex  = sqrt(2.0_dp)*sin(s*pi*x)
        st(:,s) = psi
        print '(i3,2f18.12,es11.3,f16.12,es15.3)', s, E, Eex, abs(E-Eex)/Eex, &
             simpson(psi**2,h,ng), maxval(abs(psi-ex))
     end do
     print '(a)', 'overlap matrix <psi_i|psi_j>  (should be identity):'
     do i = 1, 4
        write(*,'(4es11.2)') (simpson(st(:,i)*st(:,j),h,ng), j=1,4)
     end do
     open(11, file='p1_states.dat', status='replace')
     do j = 0, ng
        write(11,'(5es16.7)') x(j), st(j,1:4)
     end do
     close(11)
     deallocate(x, psi, ex, st)

     print '(/a)', 'Convergence of the eigenvalues in the box:'
     open(12, file='p1_partB.dat', status='replace')
     do i = 1, nB
        ng = NsB(i); hB(i) = 1.0_dp/ng
        allocate(psi(0:ng))
        do s = 1, 3
           call box_eigen(s, 1.0_dp, ng, E, psi)
           Eex = (s*pi)**2/2.0_dp
           eB(s,i) = abs(E-Eex)/Eex
        end do
        write(12,'(4es16.7)') hB(i), eB(:,i)
        deallocate(psi)
     end do
     close(12)
     do s = 1, 3
        write(*,'(a,i1,a,7es10.2,a,f5.2)') '  n=', s, ': ', eB(s,:), ' -> order', order(hB(1:5), eB(s,1:5), 5)
     end do

     ! Richardson extrapolation (error ~ h^4 -> weight 16/15, -1/15)
     allocate(psi(0:80))
     call box_eigen(1, 1.0_dp, 40, Eh, psi(0:40))
     call box_eigen(1, 1.0_dp, 80, Eh2, psi)
     ER = (16.0_dp*Eh2 - Eh)/15.0_dp
     print '(/a,f15.12,a,f15.12,a,f15.12,a,es9.2)', 'Richardson n=1: E(h)=', Eh, ' E(h/2)=', Eh2, &
          ' E_R=', ER, ' err=', abs(ER - pi**2/2)
   end program free_particle

Results, normalisation and verification
---------------------------------------

**Part A — accuracy of the integration (**\ :math:`k = 2`\ **,**
:math:`X = 10`\ **, i.e. about 3 wavelengths).**

+-------+---------+------------------+-----------+-------------------+-----------+
| **N** | **h**   | **error (exact   | **ratio** | **error (Taylor   | **ratio** |
|       |         | start)**         |           | start)**          |           |
+=======+=========+==================+===========+===================+===========+
| 25    | 0.400   | 1.55e-02         | —         | 1.14e-01          | —         |
+-------+---------+------------------+-----------+-------------------+-----------+
| 50    | 0.200   | 1.01e-03         | 15.4      | 2.71e-02          | 4.2       |
+-------+---------+------------------+-----------+-------------------+-----------+
| 100   | 0.100   | 6.29e-05         | 16.1      | 6.69e-03          | 4.1       |
+-------+---------+------------------+-----------+-------------------+-----------+
| 200   | 0.050   | 3.92e-06         | 16.0      | 1.67e-03          | 4.0       |
+-------+---------+------------------+-----------+-------------------+-----------+
| 400   | 0.025   | 2.46e-07         | 16.0      | 4.17e-04          | 4.0       |
+-------+---------+------------------+-----------+-------------------+-----------+
| 800   | 0.0125  | 1.53e-08         | 16.0      | 1.04e-04          | 4.0       |
+-------+---------+------------------+-----------+-------------------+-----------+
| 1600  | 0.00625 | 9.50e-10         | 16.1      | 2.60e-05          | 4.0       |
+-------+---------+------------------+-----------+-------------------+-----------+
| 3200  | 0.00313 | 5.40e-11         | 17.6      | 6.51e-06          | 4.0       |
+-------+---------+------------------+-----------+-------------------+-----------+

Fitted orders: :math:`p = 4.01` with the exact start, :math:`p = 2.01`
with the Taylor start — exactly as predicted by the starting-value
analysis of Part I (fault no. 2).

**Part B — box of length** :math:`L = 1`\ **,** :math:`N = 200`
**(**\ :math:`h = 0.005`\ **).**

+-------+-----------------+-----------------+---------+----------------+------------+
| **n** | **Eₙ Numerov**  | **Eₙ exact**    | **rel.  | **∫ψ²dx**      | **max|ψ −  |
|       |                 |                 | error** |                | ψₑₓ\|**    |
+=======+=================+=================+=========+================+============+
| 1     | 4.934802199274  | 4.934802200545  | 2.6e-10 | 1.000000000000 | 1.6e-11    |
+-------+-----------------+-----------------+---------+----------------+------------+
| 2     | 19.739208722038 | 19.739208802179 | 4.1e-09 | 1.000000000000 | 1.3e-11    |
+-------+-----------------+-----------------+---------+----------------+------------+
| 3     | 44.413218892273 | 44.413219804902 | 2.1e-08 | 1.000000000000 | 5.4e-12    |
+-------+-----------------+-----------------+---------+----------------+------------+
| 4     | 78.956830080506 | 78.956835208715 | 6.5e-08 | 1.000000000000 | 4.3e-12    |
+-------+-----------------+-----------------+---------+----------------+------------+

The overlap matrix :math:`\langle\psi_{i}|\psi_{j}\rangle` equals the
identity to within :math:`5 \times 10^{- 12}`: the numerical
eigenfunctions are normalised and mutually orthogonal, as eigenfunctions
of a Hermitian operator must be. The relative energy error grows like
:math:`n^{4}` because the error constant contains :math:`k^{4}h^{4}` —
higher states have shorter wavelengths and are resolved by fewer points.

.. figure:: media/image6.png
   :width: 5.83333in

   Problem 1. (a) Numerov solution of the free particle compared with    :math:`sinkx`. (b) The first four normalised eigenfunctions in the    box (dots) on top of the exact ones (grey).

Error analysis and convergence
------------------------------

.. figure:: media/image7.png
   :width: 5.83333in

   Problem 1, convergence. (a) Global error of the free-particle    integration: slope 4 with the exact start, slope 2 with the Taylor    start. (b) Relative error of :math:`E_{1},E_{2},E_{3}` in the box:    slope 4 until the round-off floor near :math:`10^{- 10}` is reached.

Observations:

- The eigenvalue errors fall with fitted orders 3.90, 4.00, 4.00 for
  :math:`n = 1,2,3`.
- For :math:`E_{1}` the error stops decreasing below
  :math:`h \approx 3 \times 10^{- 3}` and then grows slightly: this is
  the **round-off floor** (fault no. 8).
- **Richardson extrapolation** from :math:`N = 40` and :math:`N = 80`:
  :math:`E(h) = 4.934801417973`, :math:`E(h/2) = 4.934802151642` give
  :math:`E_{R} = 4.934802200554`, error :math:`9 \times 10^{- 12}` —
  better than a direct calculation with 16 times more points.
  
  
  
  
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
   
   plt.plot(x, exact, color="#888888", lw=1, label="exact sin(kx)")
   plt.plot(x[::4], psi[::4], "o", ms=4, color="#2a78d6", label="Numerov")
   plt.xlabel("x")
   plt.ylabel(r"$\psi(x)$")
   plt.legend()
   plt.show()

Fortran 90 code
---------------
The equivalent Fortran 90 code is available in the attached course materials.
*(You can use `.. literalinclude:: ../../lecture/Numerov/Numerov_codes/fortran/p1_free_particle.f90` here if you want to display the raw file).*

Results, normalisation and verification
---------------------------------------
The global error drops by a factor of 16 every time :math:`h` is halved, confirming the :math:`O(h^4)` order. With a Taylor start instead of an exact start, the error only drops by a factor of 4 (order :math:`O(h^2)`).

Error analysis and convergence
------------------------------
Richardson extrapolation from two grids provides an extra two digits of accuracy. For the box, the relative energy error grows like :math:`n^2` because higher states have shorter wavelengths and are resolved by fewer points.
