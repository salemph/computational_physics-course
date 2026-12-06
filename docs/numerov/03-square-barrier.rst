Part III — Problem 2: The square potential barrier
==================================================

.. _physics-and-analytical-solution-1:

Physics and analytical solution
-------------------------------

.. math::

   V(x) = \left\{ \begin{matrix}
   V_{0}, & 0 < x < a \\
   0, & \text{otherwise}
   \end{matrix} \right.\ \quad\quad V_{0} = 5,\ a = 1.

A particle of energy :math:`E > 0` arrives from the left. The solution
in the three regions is

.. math::

   \psi(x) = \left\{ \begin{matrix}
   Ae^{ikx} + Be^{- ikx}, & x < 0\quad\left( \text{incident} + \text{reflected} \right) \\
   Ce^{\kappa x} + De^{- \kappa x}, & 0 < x < a\quad\left( E < V_{0},\ \kappa = \sqrt{2\left( V_{0} - E \right)} \right) \\
   Fe^{ikx}, & x > a\quad\left( \text{transmitted only} \right)
   \end{matrix} \right.\ \quad\quad k = \sqrt{2E}.

For :math:`E > V_{0}` replace :math:`\kappa \rightarrow iq` with
:math:`q = \sqrt{2\left( E - V_{0} \right)}`. Continuity of :math:`\psi`
and :math:`\psi'` at :math:`x = 0` and :math:`x = a` gives four linear
equations; eliminating :math:`B,C,D` yields the transmission and
reflection coefficients

.. math::

   T = \left| \frac{F}{A} \right|^{2} = \left\{ \begin{matrix}
   \left\lbrack 1 + \frac{V_{0}^{2}\sinh^{2}(\kappa a)}{4E\left( V_{0} - E \right)} \right\rbrack^{- 1}, & E < V_{0}\quad\text{(tunnelling)} \\
   \left\lbrack 1 + \frac{V_{0}^{2}\sin^{2}(qa)}{4E\left( E - V_{0} \right)} \right\rbrack^{- 1}, & E > V_{0}
   \end{matrix} \right.\ \quad\quad R = \left| \frac{B}{A} \right|^{2} = 1 - T.

At :math:`E = V_{0}` both formulas tend to
:math:`T = \left( 1 + V_{0}a^{2}/2 \right)^{- 1}`. Above the barrier,
**transmission resonances** :math:`T = 1` occur when :math:`qa = n\pi`,
i.e. :math:`E = V_{0} + n^{2}\pi^{2}/2a^{2}`; the first one is
:math:`E = 9.9348`.

**Normalisation of a scattering state.** :math:`\psi` is not
square-integrable, so the normalisation is fixed by the *incident
amplitude* (:math:`A = 1`) and the meaningful check is conservation of
the probability current

.. math:: j = \frac{1}{2i}\left( \psi^{*}\psi' - \psi\psi^{*'} \right),\quad\quad j_{\text{inc}} = j_{\text{refl}} + j_{\text{trans}}\mspace{6mu} \Leftrightarrow \mspace{6mu} R + T = 1.

.. _numerical-scheme-1:

Numerical scheme
----------------

- **Backward integration.** Because the solution on the right contains
  only one wave, we fix :math:`F = 1` and start there:

.. math:: \psi_{N} = e^{ikx_{N}},\quad\quad\psi_{N - 1} = e^{ikx_{N - 1}}\quad\left( \text{exact starting values} \right).

- The recursion is run backwards with **complex** arithmetic,

.. math:: \psi_{j - 1} = \frac{\left( 12 - 10c_{j} \right)\,\psi_{j} - c_{j + 1}\psi_{j + 1}}{c_{j - 1}},\quad\quad j = N - 1,\ldots,1.

- No energy search is needed: every :math:`E > 0` is allowed (continuous
  spectrum).

- **Extracting** :math:`A` **and** :math:`B`\ **.** On the two leftmost
  nodes, which lie in the free region,

.. math::

   \begin{pmatrix}
   e^{ikx_{0}} & e^{- ikx_{0}} \\
   e^{ikx_{1}} & e^{- ikx_{1}}
   \end{pmatrix}\begin{pmatrix}
   A \\
   B
   \end{pmatrix} = \begin{pmatrix}
   \psi_{0} \\
   \psi_{1}
   \end{pmatrix},\quad\quad T = \frac{1}{|A|^{2}},\quad R = \frac{|B|^{2}}{|A|^{2}}.

- **The discontinuity (fault no. 3).** Numerov’s
  :math:`O\left( h^{4} \right)` accuracy assumes that :math:`\psi^{(6)}`
  exists. At a step in :math:`V`, :math:`\psi''` jumps and
  :math:`\psi'''` jumps by
  :math:`- \left\lbrack k^{2} \right\rbrack\psi'`. Three treatments are
  compared:

  1. *misaligned grid* — the edges fall inside a cell;
  2. *aligned grid* — the edges are grid nodes and :math:`V` there is
     set to the mean value :math:`V_{0}/2`;
  3. *corrected scheme* — aligned grid, plus (a) every stencil centred
     **off** an edge uses the one-sided value of :math:`V` at a
     neighbouring edge node (the value on its own side), and (b) the
     stencil centred **on** an edge node :math:`x_{e}` receives the jump
     correction derived by repeating the Taylor expansion of Part I with
     one-sided derivatives:

.. math:: \delta = - \frac{h^{3}}{12}\,\left\lbrack k^{2} \right\rbrack_{e}\,\psi'\left( x_{e} \right),\quad\quad\left\lbrack k^{2} \right\rbrack_{e} = k^{2}\left( x_{e}^{+} \right) - k^{2}\left( x_{e}^{-} \right),

- added to the right-hand side of the recursion.
  :math:`\psi'\left( x_{e} \right)` is needed only to
  :math:`O\left( h^{2} \right)` and is taken from the already computed
  side:
  :math:`\psi'\left( x_{e} \right) \approx \left( - 3\psi_{e} + 4\psi_{e + 1} - \psi_{e + 2} \right)/2h`.

Derivation of (b) in one line: with one-sided expansions,
:math:`\psi_{e + 1} + \psi_{e - 1} - 2\psi_{e}` contains the term
:math:`\frac{h^{3}}{6}\left( \psi'''_{+} - \psi'''_{-} \right)`, whereas
the Numerov combination with :math:`\bar{V} = V_{0}/2` reproduces only
:math:`\frac{h^{3}}{12}\left( \psi'''_{+} - \psi'''_{-} \right)`. The
difference
:math:`\frac{h^{3}}{12}\lbrack\psi'''\rbrack = - \frac{h^{3}}{12}\left\lbrack k^{2} \right\rbrack\psi'`
is a local :math:`O\left( h^{3} \right)` error which, by the argument of
Part I, would give a global :math:`O\left( h^{2} \right)` error unless
it is added back.

.. _logic-chart-1:

Logic chart
-----------

.. figure:: media/image8.png
   :width: 3.20833in

   Logic chart of the barrier program (corrected scheme).

.. _python-3-code-1:

Python 3 code
-------------

File: ``p2_square_barrier.py``

::

   #!/usr/bin/env python3
   """
   Problem 2 -- RECTANGULAR (SQUARE) POTENTIAL BARRIER with the Numerov method
   ===========================================================================
   Units: hbar = m = 1.  V(x) = V0 for 0 < x < a, 0 elsewhere.
   psi''(x) = -k^2(x) psi(x),  k^2(x) = 2 [E - V(x)]   (k^2 < 0 inside barrier if E < V0)

   Scattering boundary conditions (wave incident from the left):
       x < 0 :  psi = A e^{ikx} + B e^{-ikx}      (incident + reflected)
       x > a :  psi = F e^{ikx}                    (transmitted only)
   Numerical strategy ("backward integration"):
       choose F = 1, impose psi = e^{ikx} at the two right-most grid points,
       integrate the COMPLEX Numerov recursion from right to left,
       at the two left-most grid points decompose psi into A, B.
       T = |F/A|^2 = 1/|A|^2,   R = |B/A|^2.
   Verification ("normalisation" of a scattering state = probability-flux
   conservation):  R + T = 1.   Accuracy: compare T with the analytic formula.

   Discontinuity issue: V jumps at x = 0 and x = a.  Numerov's O(h^4) error
   assumes a smooth psi''.  We study two grids:
       (i)  edges ON grid nodes, with V(edge) = V0/2 (mean value)  -> O(h^4)
       (ii) edges falling INSIDE a cell (misaligned grid)            -> O(h^2) or worse
   Outputs: tables + p2_wavefunction.png, p2_transmission.png, p2_convergence.png
   """
   import numpy as np
   import matplotlib
   matplotlib.use("Agg")
   import matplotlib.pyplot as plt

   C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
   V0, A_WIDTH = 5.0, 1.0           # barrier height and width


   def T_exact(E, V0=V0, a=A_WIDTH):
       """Analytic transmission coefficient of a rectangular barrier."""
       if abs(E - V0) < 1e-12:
           return 1.0 / (1.0 + V0 * a * a / 2.0)           # limit E -> V0  (m = hbar = 1)
       if E < V0:
           kap = np.sqrt(2.0 * (V0 - E))
           return 1.0 / (1.0 + V0 ** 2 * np.sinh(kap * a) ** 2 / (4.0 * E * (V0 - E)))
       q = np.sqrt(2.0 * (E - V0))
       return 1.0 / (1.0 + V0 ** 2 * np.sin(q * a) ** 2 / (4.0 * E * (E - V0)))


   def potential(x, h, aligned):
       V = np.where((x > 0.0) & (x < A_WIDTH), V0, 0.0)
       edges = []
       if aligned:                                          # mean value on the edge nodes
           for xe in (0.0, A_WIDTH):
               i = np.where(np.isclose(x, xe, atol=1e-3 * h))[0]
               if len(i):
                   V[i[0]] = V0 / 2
                   edges.append(i[0])
       return V, edges


   def scatter(E, h, mode="corrected", Lpad=2.0, return_wave=False):
       """mode = 'misaligned' : barrier edges fall inside grid cells
                 'aligned'    : edges on nodes, V(edge) = V0/2
                 'corrected'  : aligned + jump correction term delta at edge nodes"""
       k = np.sqrt(2.0 * E)
       aligned = mode != "misaligned"
       shift = 0.0 if aligned else 0.37 * h                 # edges inside cells if shifted
       xl, xr = -Lpad + shift, A_WIDTH + Lpad + shift
       N = int(round((xr - xl) / h))
       x = xl + h * np.arange(N + 1)
       V, edges = potential(x, h, aligned)
       k2 = 2.0 * (E - V)
       c = 1.0 + h * h * k2 / 12.0
       is_edge = np.zeros(N + 1, dtype=bool)
       is_edge[edges] = True
       jump = {}
       if mode == "corrected":
           for i in edges:   # jump of k^2 across the edge node: right limit - left limit
               jump[i] = 2.0 * (E - V[i + 1]) - 2.0 * (E - V[i - 1])
       psi = np.zeros(N + 1, dtype=complex)
       psi[N], psi[N - 1] = np.exp(1j * k * x[N]), np.exp(1j * k * x[N - 1])   # F = 1
       for n in range(N - 1, 0, -1):                       # backward Numerov
           cp, cm = c[n + 1], c[n - 1]
           if mode == "corrected" and not is_edge[n]:
               # a stencil centred OFF the edge must see the ONE-SIDED value of V
               # at a neighbouring edge node (the value on its own side), not V0/2
               if is_edge[n + 1]:
                   cp = 1.0 + h * h * 2.0 * (E - V[n]) / 12.0
               if is_edge[n - 1]:
                   cm = 1.0 + h * h * 2.0 * (E - V[n]) / 12.0
           rhs = (12.0 - 10.0 * c[n]) * psi[n] - cp * psi[n + 1]
           if n in jump:
               # stencil centred ON the edge: V0/2 at the centre + jump term
               # delta = -h^3/12 [k^2] psi'(x_n), psi' from the known right side (O(h^2))
               dpsi = (-3.0 * psi[n] + 4.0 * psi[n + 1] - psi[n + 2]) / (2.0 * h)
               rhs += -h ** 3 / 12.0 * jump[n] * dpsi
           psi[n - 1] = rhs / cm
       # decomposition  psi = A e^{ikx} + B e^{-ikx}  at x0, x1
       M = np.array([[np.exp(1j * k * x[0]), np.exp(-1j * k * x[0])],
                     [np.exp(1j * k * x[1]), np.exp(-1j * k * x[1])]])
       Acoef, Bcoef = np.linalg.solve(M, psi[:2])
       T = 1.0 / abs(Acoef) ** 2
       R = abs(Bcoef) ** 2 / abs(Acoef) ** 2
       if return_wave:
           return T, R, x, psi / Acoef                      # incident amplitude -> 1
       return T, R


   def slope(h, e):
       return np.polyfit(np.log(h), np.log(e), 1)[0]


   def main():
       print("=" * 74)
       print(f"Square barrier  V0 = {V0},  a = {A_WIDTH}   (hbar = m = 1)")
       print("=" * 74)
       h = 0.01
       print(f"{'E':>6} {'T_numerov':>14} {'T_exact':>14} {'|dT|':>10} {'R':>12} {'R+T-1':>11}")
       for E in (0.5, 1.0, 2.5, 4.0, 4.9, 5.1, 6.0, 8.0, 9.935, 12.0, 15.0):
           T, R = scatter(E, h)
           print(f"{E:6.3f} {T:14.10f} {T_exact(E):14.10f} {abs(T-T_exact(E)):10.2e} "
                 f"{R:12.8f} {R+T-1:11.2e}")

       # ------------------------------------------------ convergence study
       hs = np.array([0.1, 0.05, 0.025, 0.0125, 0.00625, 0.003125, 0.0015625])
       Es = (2.0, 8.0)
       modes = ("misaligned", "aligned", "corrected")
       err = {(E, m): [] for E in Es for m in modes}
       flux = {(E, m): [] for E in Es for m in modes}
       for E in Es:
           for m in modes:
               for hh in hs:
                   T, R = scatter(E, hh, mode=m)
                   err[E, m].append(abs(T - T_exact(E)))
                   flux[E, m].append(abs(R + T - 1.0))
       for E in Es:
           print(f"\nConvergence of T at E = {E}   (T_exact = {T_exact(E):.12f})")
           print(f"{'h':>10} {'misaligned':>12} {'aligned V0/2':>13} {'corrected':>12} {'|R+T-1| corr.':>14}")
           for i, hh in enumerate(hs):
               print(f"{hh:10.6f} {err[E,'misaligned'][i]:12.2e} {err[E,'aligned'][i]:13.2e} "
                     f"{err[E,'corrected'][i]:12.2e} {flux[E,'corrected'][i]:14.1e}")
           print("observed order: " + ", ".join(f"{m} = {slope(hs[:5], err[E, m][:5]):.2f}" for m in modes))

       # ------------------------------------------------ figures
       fig, ax = plt.subplots(figsize=(8, 3.6))
       for i, E in enumerate((2.0, 8.0)):
           T, R, x, psi = scatter(E, 0.005, return_wave=True)
           ax.plot(x, abs(psi) ** 2, color=C[i], lw=2, label=f"E = {E}  (T = {T:.4f})")
       ax.axvspan(0, A_WIDTH, color="#cccccc", alpha=.5, lw=0)
       ax.text(A_WIDTH / 2, ax.get_ylim()[1] * .92, f"barrier V0={V0}", ha="center", fontsize=8)
       ax.set(xlabel="x", ylabel=r"$|\psi(x)|^2$  (incident amplitude 1)",
              title="Probability density across the barrier")
       ax.legend(frameon=False, fontsize=8, loc="upper right")
       ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=.25)
       fig.tight_layout(); fig.savefig("p2_wavefunction.png", dpi=170)

       Eg = np.linspace(0.05, 20, 400)
       Tn = np.array([scatter(E, 0.01)[0] for E in Eg])
       Te = np.array([T_exact(E) for E in Eg])
       fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
       ax[0].plot(Eg, Te, color="#888888", lw=1, label="analytic")
       ax[0].plot(Eg[::8], Tn[::8], "o", ms=4, color=C[0], label="Numerov h=0.01")
       ax[0].axvline(V0, color="#888888", ls=":", lw=1)
       ax[0].set(xlabel="E", ylabel="T(E)", title="(a) Transmission coefficient")
       ax[0].legend(frameon=False, fontsize=8, loc="lower right")
       ax[1].semilogy(Eg, abs(Tn - Te) + 1e-18, color=C[1], lw=1.5)
       ax[1].set(xlabel="E", ylabel=r"$|T_{num}-T_{exact}|$", title="(b) Absolute error, h = 0.01")
       for a in ax:
           a.spines[["top", "right"]].set_visible(False); a.grid(alpha=.25)
       fig.tight_layout(); fig.savefig("p2_transmission.png", dpi=170)

       fig, ax = plt.subplots(1, 2, figsize=(10, 3.9), sharey=True)
       styles = {"misaligned": ("s--", C[1]), "aligned": ("^-.", C[3]), "corrected": ("o-", C[0])}
       labels = {"misaligned": "edges inside cells", "aligned": "edges on nodes, V=V0/2",
                 "corrected": "edges on nodes + jump correction"}
       for j, E in enumerate(Es):
           for m in modes:
               st, col = styles[m]
               ax[j].loglog(hs, err[E, m], st, color=col, lw=2, ms=5, label=labels[m])
           e0 = err[E, "corrected"][0]
           ax[j].loglog(hs, e0 * (hs / hs[0]) ** 4, ":", color="#888888", lw=1, label=r"$\propto h^4$")
           ax[j].loglog(hs, err[E, "aligned"][0] * (hs / hs[0]) ** 2, "-", color="#bbbbbb", lw=1, label=r"$\propto h^2$")
           ax[j].set(xlabel="step h", title=f"E = {E}" + ("  (tunnelling)" if E < V0 else "  (above barrier)"))
           ax[j].spines[["top", "right"]].set_visible(False); ax[j].grid(alpha=.25, which="both")
       ax[0].set_ylabel(r"$|T_{num}-T_{exact}|$")
       ax[0].legend(frameon=False, fontsize=7, loc="lower right")
       fig.tight_layout(); fig.savefig("p2_convergence.png", dpi=170)
       print("\nfigures written: p2_wavefunction.png, p2_transmission.png, p2_convergence.png")


   if __name__ == "__main__":
       main()

.. _fortran-90-code-1:

Fortran 90 code
---------------

File: ``p2_square_barrier.f90``

::

   !=======================================================================
   ! Problem 2 -- RECTANGULAR POTENTIAL BARRIER with the Numerov method
   ! Units hbar = m = 1.  V = V0 for 0 < x < a, 0 elsewhere.
   ! psi'' = -k^2(x) psi,  k^2 = 2(E - V)
   !
   ! Backward integration of the COMPLEX Numerov recursion from the right,
   ! where psi = exp(ikx) (transmitted wave, F = 1), to the left, where
   ! psi = A exp(ikx) + B exp(-ikx).   T = 1/|A|^2,  R = |B|^2/|A|^2.
   ! Checks: R + T = 1 (flux conservation) and T vs analytic formula.
   ! Three treatments of the potential discontinuity (mode):
   !   1 = misaligned : barrier edges inside grid cells
   !   2 = aligned    : edges on grid nodes, V(edge) = V0/2
   !   3 = corrected  : aligned + one-sided V in neighbouring stencils
   !                    + jump term delta = -h^3/12 [k^2] psi'(edge)
   ! Output : screen tables + p2_T.dat, p2_conv.dat, p2_wave.dat
   ! Compile: gfortran -O2 -o p2 p2_square_barrier.f90 && ./p2
   !=======================================================================
   module barrier
     implicit none
     integer,  parameter :: dp = kind(1.0d0)
     real(dp), parameter :: V0 = 5.0_dp, aw = 1.0_dp, Lpad = 2.0_dp
     complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)
   contains
     function T_exact(E) result(T)
       real(dp), intent(in) :: E
       real(dp) :: T, kap, q
       if (abs(E - V0) < 1.0d-12) then
          T = 1.0_dp/(1.0_dp + V0*aw*aw/2.0_dp)
       else if (E < V0) then
          kap = sqrt(2.0_dp*(V0 - E))
          T = 1.0_dp/(1.0_dp + V0**2*sinh(kap*aw)**2/(4.0_dp*E*(V0 - E)))
       else
          q = sqrt(2.0_dp*(E - V0))
          T = 1.0_dp/(1.0_dp + V0**2*sin(q*aw)**2/(4.0_dp*E*(E - V0)))
       end if
     end function T_exact

     subroutine scatter(E, h, mode, T, R, wavefile)
       real(dp), intent(in)  :: E, h
       integer,  intent(in)  :: mode
       real(dp), intent(out) :: T, R
       character(len=*), intent(in), optional :: wavefile
       real(dp), allocatable :: x(:), Vx(:), k2(:), c(:), jump(:)
       logical,  allocatable :: edge(:)
       complex(dp), allocatable :: psi(:)
       complex(dp) :: rhs, dpsi, M(2,2), det, Ac, Bc
       real(dp) :: k, xl, xr, shift, cp, cm
       integer  :: N, i, j

       k = sqrt(2.0_dp*E)
       shift = 0.0_dp
       if (mode == 1) shift = 0.37_dp*h
       xl = -Lpad + shift; xr = aw + Lpad + shift
       N = nint((xr - xl)/h)
       allocate(x(0:N), Vx(0:N), k2(0:N), c(0:N), psi(0:N), edge(0:N), jump(0:N))
       x = [(xl + i*h, i=0,N)]
       Vx = 0.0_dp; edge = .false.; jump = 0.0_dp
       where (x > 0.0_dp .and. x < aw) Vx = V0
       if (mode /= 1) then                       ! edge nodes get the mean value
          do i = 0, N
             if (abs(x(i)) < 1.0d-3*h .or. abs(x(i) - aw) < 1.0d-3*h) then
                Vx(i) = V0/2.0_dp; edge(i) = .true.
             end if
          end do
       end if
       k2 = 2.0_dp*(E - Vx)
       c  = 1.0_dp + h*h*k2/12.0_dp
       if (mode == 3) then
          do i = 1, N-1
             if (edge(i)) jump(i) = 2.0_dp*(E - Vx(i+1)) - 2.0_dp*(E - Vx(i-1))
          end do
       end if

       psi(N)   = exp(iu*k*x(N))                 ! transmitted wave, F = 1
       psi(N-1) = exp(iu*k*x(N-1))
       do j = N-1, 1, -1                         ! backward Numerov
          cp = c(j+1); cm = c(j-1)
          if (mode == 3 .and. .not. edge(j)) then
             if (edge(j+1)) cp = 1.0_dp + h*h*2.0_dp*(E - Vx(j))/12.0_dp
             if (edge(j-1)) cm = 1.0_dp + h*h*2.0_dp*(E - Vx(j))/12.0_dp
          end if
          rhs = (12.0_dp - 10.0_dp*c(j))*psi(j) - cp*psi(j+1)
          if (mode == 3 .and. edge(j)) then
             dpsi = (-3.0_dp*psi(j) + 4.0_dp*psi(j+1) - psi(j+2))/(2.0_dp*h)
             rhs  = rhs - h**3/12.0_dp*jump(j)*dpsi
          end if
          psi(j-1) = rhs/cm
       end do

       ! solve [e^{ikx0} e^{-ikx0}; e^{ikx1} e^{-ikx1}] (A,B) = (psi0, psi1)
       M(1,1) = exp(iu*k*x(0)); M(1,2) = exp(-iu*k*x(0))
       M(2,1) = exp(iu*k*x(1)); M(2,2) = exp(-iu*k*x(1))
       det = M(1,1)*M(2,2) - M(1,2)*M(2,1)
       Ac  = ( M(2,2)*psi(0) - M(1,2)*psi(1))/det
       Bc  = (-M(2,1)*psi(0) + M(1,1)*psi(1))/det
       T = 1.0_dp/abs(Ac)**2
       R = abs(Bc)**2/abs(Ac)**2

       if (present(wavefile)) then
          open(20, file=wavefile, status='replace')
          do i = 0, N
             write(20,'(2es16.7)') x(i), abs(psi(i)/Ac)**2
          end do
          close(20)
       end if
       deallocate(x, Vx, k2, c, psi, edge, jump)
     end subroutine scatter

     function order(h, e, m) result(p)
       integer,  intent(in) :: m
       real(dp), intent(in) :: h(m), e(m)
       real(dp) :: p, lx(m), ly(m)
       lx = log(h); ly = log(e)
       p = (m*sum(lx*ly) - sum(lx)*sum(ly)) / (m*sum(lx*lx) - sum(lx)**2)
     end function order
   end module barrier

   program square_barrier
     use barrier
     implicit none
     real(dp) :: Elist(11) = [0.5_dp, 1.0_dp, 2.5_dp, 4.0_dp, 4.9_dp, 5.1_dp, 6.0_dp, &
                              8.0_dp, 9.935_dp, 12.0_dp, 15.0_dp]
     real(dp) :: hs(7) = [0.1_dp, 0.05_dp, 0.025_dp, 0.0125_dp, 0.00625_dp, 0.003125_dp, 0.0015625_dp]
     real(dp) :: Es(2) = [2.0_dp, 8.0_dp]
     real(dp) :: err(3,7), fl(7), T, R, E
     integer  :: i, ie, md

     print '(a)', repeat('=',74)
     print '(a)', 'Square barrier  V0 = 5,  a = 1   (hbar = m = 1),  h = 0.01, corrected scheme'
     print '(a)', repeat('=',74)
     print '(a6,2a15,a11,a13,a12)', 'E', 'T_numerov', 'T_exact', '|dT|', 'R', 'R+T-1'
     do i = 1, 11
        call scatter(Elist(i), 0.01_dp, 3, T, R)
        print '(f6.3,2f15.10,es11.2,f13.8,es12.2)', Elist(i), T, T_exact(Elist(i)), &
             abs(T - T_exact(Elist(i))), R, R + T - 1.0_dp
     end do

     open(11, file='p2_T.dat', status='replace')
     do i = 1, 400
        E = 0.05_dp + (20.0_dp - 0.05_dp)*(i-1)/399.0_dp
        call scatter(E, 0.01_dp, 3, T, R)
        write(11,'(3es16.7)') E, T, T_exact(E)
     end do
     close(11)

     open(12, file='p2_conv.dat', status='replace')
     do ie = 1, 2
        do i = 1, 7
           do md = 1, 3
              call scatter(Es(ie), hs(i), md, T, R)
              err(md,i) = abs(T - T_exact(Es(ie)))
              if (md == 3) fl(i) = abs(R + T - 1.0_dp)
           end do
           write(12,'(f6.2,5es16.7)') Es(ie), hs(i), err(:,i), fl(i)
        end do
        print '(/a,f4.1,a,f15.12)', 'Convergence of T at E = ', Es(ie), '   T_exact = ', T_exact(Es(ie))
        print '(a10,a13,a14,a13,a15)', 'h', 'misaligned', 'aligned V0/2', 'corrected', '|R+T-1| corr.'
        do i = 1, 7
           print '(f10.6,es13.2,es14.2,es13.2,es15.1)', hs(i), err(:,i), fl(i)
        end do
        print '(a,3f6.2)', 'observed order (misaligned, aligned, corrected): ', &
             order(hs(1:5), err(1,1:5), 5), order(hs(1:5), err(2,1:5), 5), order(hs(1:5), err(3,1:5), 5)
     end do
     close(12)

     call scatter(2.0_dp, 0.005_dp, 3, T, R, 'p2_wave_E2.dat')
     call scatter(8.0_dp, 0.005_dp, 3, T, R, 'p2_wave_E8.dat')
   end program square_barrier

.. _results-normalisation-and-verification-1:

Results, normalisation and verification
---------------------------------------

Transmission for :math:`V_{0} = 5`, :math:`a = 1`, :math:`h = 0.01`,
corrected scheme:

+-------+--------------+--------------+------------+------------+----------+
| **E** | **T          | **T exact**  | **\|ΔT\|** | **R**      | **R + T  |
|       | Numerov**    |              |            |            | − 1**    |
+=======+==============+==============+============+============+==========+
| 0.5   | 0.0035743425 | 0.0035743427 | 1.8e-10    | 0.99642566 | -9.9e-11 |
+-------+--------------+--------------+------------+------------+----------+
| 1.0   | 0.0089257613 | 0.0089257617 | 3.8e-10    | 0.99107424 | -2.5e-10 |
+-------+--------------+--------------+------------+------------+----------+
| 2.5   | 0.0446653204 | 0.0446653217 | 1.3e-09    | 0.95533468 | -1.2e-09 |
+-------+--------------+--------------+------------+------------+----------+
| 4.0   | 0.1459692940 | 0.1459692993 | 5.3e-09    | 0.85403070 | -4.1e-09 |
+-------+--------------+--------------+------------+------------+----------+
| 4.9   | 0.2684067226 | 0.2684067332 | 1.1e-08    | 0.73159327 | -7.5e-09 |
+-------+--------------+--------------+------------+------------+----------+
| 5.1   | 0.3037780173 | 0.3037780296 | 1.2e-08    | 0.69622197 | -8.4e-09 |
+-------+--------------+--------------+------------+------------+----------+
| 6.0   | 0.4959493199 | 0.4959493430 | 2.3e-08    | 0.50405067 | -1.4e-08 |
+-------+--------------+--------------+------------+------------+----------+
| 8.0   | 0.9041154211 | 0.9041154557 | 3.5e-08    | 0.09588455 | -2.5e-08 |
+-------+--------------+--------------+------------+------------+----------+
| 9.935 | 0.9999999717 | 0.9999999995 | 2.8e-08    | 0.00000000 | -2.8e-08 |
+-------+--------------+--------------+------------+------------+----------+
| 12.0  | 0.9768235598 | 0.9768235914 | 3.2e-08    | 0.02317641 | -2.7e-08 |
+-------+--------------+--------------+------------+------------+----------+
| 15.0  | 0.9621790687 | 0.9621791216 | 5.3e-08    | 0.03782090 | -2.7e-08 |
+-------+--------------+--------------+------------+------------+----------+

Tunnelling (:math:`E < V_{0}`) gives small but finite :math:`T`; above
the barrier :math:`T` oscillates and reaches 1 at the resonance
:math:`E \approx 9.935`.

.. figure:: media/image9.png
   :width: 5.25in

   Problem 2. Probability density for an incident wave of unit    amplitude. For :math:`E = 2` (tunnelling) the standing-wave pattern    on the left shows strong reflection and :math:`|\psi|^{2}` decays    exponentially inside the barrier; for :math:`E = 8` the wave passes    almost freely. On the right :math:`|\psi|^{2} = T` is constant (pure    travelling wave).

.. figure:: media/image10.png
   :width: 5.83333in

   Problem 2. (a) Numerical and analytical transmission coefficients.    (b) Absolute error over the whole energy range at :math:`h = 0.01`.

**An important lesson about the flux check.** With the *uncorrected*
schemes, :math:`R + T - 1` came out at the :math:`10^{- 14}` level for
every :math:`h`, although :math:`T` itself was wrong by up to
:math:`10^{- 4}` (e.g. aligned grid, :math:`h = 0.01`, :math:`E = 4`:
:math:`|\Delta T| = 2.5 \times 10^{- 5}`,
:math:`R + T - 1 = 5 \times 10^{- 14}`). The reason: the three-term
Numerov recursion with real coefficients conserves a discrete Wronskian
*exactly*, so the discrete current is conserved whatever the
discretisation error. :math:`R + T = 1` **is a necessary consistency
check, not a measure of accuracy.** Accuracy must be measured against
the analytical :math:`T` or by grid refinement. (The corrected scheme
couples four points at the two edge nodes and therefore conserves the
current only to :math:`O\left( h^{4} \right)`, which is why
:math:`R + T - 1` is of the same size as :math:`\Delta T` in the table
above.)

.. _error-analysis-and-convergence-1:

Error analysis and convergence
------------------------------

+-----------+--------------+-----------+-------------+--------------+-----------+-------------+
| **h**     | **misaligned | **aligned | **corrected | **misaligned | **aligned | **corrected |
|           | E=2**        | V₀/2      | E=2**       | E=8**        | V₀/2      | E=8**       |
|           |              | E=2**     |             |              | E=8**     |             |
+===========+==============+===========+=============+==============+===========+=============+
| 0.1       | 8.9e-05      | 1.3e-04   | 8.4e-06     | 3.3e-03      | 6.1e-03   | 3.1e-04     |
+-----------+--------------+-----------+-------------+--------------+-----------+-------------+
| 0.05      | 2.3e-05      | 3.9e-05   | 5.4e-07     | 8.0e-04      | 1.6e-03   | 2.1e-05     |
+-----------+--------------+-----------+-------------+--------------+-----------+-------------+
| 0.025     | 5.7e-06      | 1.1e-05   | 3.4e-08     | 2.0e-04      | 3.9e-04   | 1.3e-06     |
+-----------+--------------+-----------+-------------+--------------+-----------+-------------+
| 0.0125    | 1.4e-06      | 2.8e-06   | 2.2e-09     | 5.0e-05      | 9.9e-05   | 8.5e-08     |
+-----------+--------------+-----------+-------------+--------------+-----------+-------------+
| 0.00625   | 3.6e-07      | 7.0e-07   | 1.4e-10     | 1.2e-05      | 2.5e-05   | 5.3e-09     |
+-----------+--------------+-----------+-------------+--------------+-----------+-------------+
| 0.003125  | 8.9e-08      | 1.8e-07   | 7.9e-12     | 3.1e-06      | 6.2e-06   | 3.2e-10     |
+-----------+--------------+-----------+-------------+--------------+-----------+-------------+
| 0.0015625 | 2.2e-08      | 4.4e-08   | 5.2e-12     | 7.8e-07      | 1.6e-06   | 5.9e-12     |
+-----------+--------------+-----------+-------------+--------------+-----------+-------------+
| **order** | **1.99**     | **1.90**  | **3.98**    | **2.01**     | **1.98**  | **3.96**    |
+-----------+--------------+-----------+-------------+--------------+-----------+-------------+

.. figure:: media/image11.png
   :width: 5.83333in

   Problem 2, convergence of :math:`T`. A step in the potential reduces    Numerov to second order whether or not the edge lies on a node; only    the corrected treatment restores the fourth order (slope 4), until    the round-off floor.

Conclusions: (i) a discontinuous potential is the most common way to
lose the advertised accuracy of Numerov without noticing; (ii) simply
placing the edge on a node and using :math:`V_{0}/2` does **not** help;
(iii) with the one-sided-potential rule and the :math:`h^{3}` jump term
the method is again fourth order, and at :math:`h = 0.0125` it is about
600 times more accurate than the naive scheme.
