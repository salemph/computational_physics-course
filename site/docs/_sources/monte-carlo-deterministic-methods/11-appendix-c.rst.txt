Appendix C — Program Listings
=============================

All programs are distributed in the accompanying archive
``lecture_codes.zip`` with the same directory layout. Python 3 (NumPy,
SciPy and Matplotlib for the study scripts only); Fortran 90 compiled
with ``gfortran -O2`` (Monte Carlo codes additionally
``-ffp-contract=off``).

C.1 Monte Carlo (Chapter 1)
---------------------------

*Listing —* ``mc/rng.py``

::

   """rng.py -- portable 48-bit multiplicative congruential generator.

   x_{n+1} = g \* x_n  mod 2^48,   g = 5^19   (the classic MCNP4 generator).

   xi_n    = x_n / 2^48  in (0,1).

   The multiplication is split into 24-bit halves so that the *same* integer

   arithmetic can be written in Fortran 90 with 64-bit integers without

   overflow.  Python and Fortran therefore produce bit-identical streams,

   which lets us cross-check the two implementations history by history.

   """

   G = 5\*19

   G_HI, G_LO = G >> 24, G & 0xFFFFFF

   M24 = 1 << 24

   M48 = 1 << 48


   class LCG48:

       def __init__(self, seed=19073486328125):

           self.x = seed % M48

           if self.x % 2 == 0:          # multiplicative LCG needs an odd seed

               self.x += 1

       def next(self):

           x = self.x

           x_hi, x_lo = x >> 24, x & 0xFFFFFF

           # (x\*g) mod 2^48 using only products < 2^48  (mirrors the Fortran code)

           mid = (x_hi * G_LO + x_lo * G_HI) % M24

           self.x = (x_lo * G_LO + mid * M24) % M48

           return self.x / M48


   class BadLCG:

       """Kalos & Whitlock (2008) Eq. 9.22: lambda = 2^18+1, P = 2^35, b = 1."""

       def __init__(self, seed=314159265):

           self.x = seed

       def next(self):

           self.x = ((2\*18 + 1) \* self.x + 1) % (2\*35)

           return self.x / 2\*35

*Listing —* ``mc/rng_mod.f90``

::

   ! rng_mod.f90 -- portable 48-bit multiplicative congruential generator

   !   x_{n+1} = g\*x_n mod 2^48 , g = 5^19 ; xi = x/2^48

   ! Integer products are split into 24-bit halves so every intermediate

   ! value is < 2^48 and fits a 64-bit signed integer: bit-identical to rng.py.

   module rng_mod

     implicit none

     integer, parameter :: i8 = selected_int_kind(18)

     integer, parameter :: dp = kind(1.0d0)

     integer(i8), parameter :: G    = 19073486328125_i8        ! 5\*19

     integer(i8), parameter :: M24  = 16777216_i8              ! 2\*24

     integer(i8), parameter :: M48  = 281474976710656_i8       ! 2\*48

     integer(i8), parameter :: G_HI = G / M24, G_LO = mod(G, M24)

     integer(i8), save :: state = 19073486328125_i8

   contains

     subroutine rng_seed(s)

       integer(i8), intent(in) :: s

       state = mod(s, M48)

       if (mod(state, 2_i8) == 0) state = state + 1

     end subroutine rng_seed

     function rng() result(xi)

       real(dp) :: xi

       integer(i8) :: x_hi, x_lo, mid

       x_hi = state / M24

       x_lo = mod(state, M24)

       mid   = mod(x_hi*G_LO + x_lo*G_HI, M24)

       state = mod(x_lo*G_LO + mid*M24, M48)

       xi = real(state, dp) / real(M48, dp)

     end function rng

   end module rng_mod

*Listing —* ``mc/mc_keff.py``

::

   #!/usr/bin/env python3

   """mc_keff.py -- analog one-group Monte Carlo k-eigenvalue (power iteration).

   Geometry : bare slab  -a < x < a   (geom='slab')

              bare sphere r < R       (geom='sphere')

   Physics  : one energy group, isotropic scattering, nu neutrons per fission.

   Estimator: collision estimator  k = (1/N) * sum_collisions nu*Sig_f/Sig_t .

   Algorithm (Lewis & Miller 1984, Sec. 7-8; Kalos & Whitlock 2008, Ch. 6):

     1. N source sites (generation 0) sampled uniformly in the body.

     2. Each neutron is tracked: free flight s = -ln(xi)/Sig_t, test leakage,

        collide: scatter / fission / capture chosen with one random number.

     3. Fission sites (int(nu/k + xi) per fission) form the next generation.

     4. Bank is renormalised to N by sampling with replacement.

     5. Skip n_inactive generations (source convergence), average the rest.

   The random-number consumption order is identical to mc_keff.f90, so the

   two programs reproduce each other's tallies.

   usage: python3 mc_keff.py slab 2.256751 PUb 2000 50 250

          (geom, size(cm), material PUaPUbUa|Ub, N per generation, inactive, active)

   """

   import math

   import sys

   from rng import LCG48

   MATERIALS = {   # Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)

       'PUa': dict(nu=3.24, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),

       'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),

       'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),

       'Ub':  dict(nu=2.797101, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),

   }


   GEN_FLUX = []      # per-generation flux tallies (for correlation studies)


   def run(geom, size, mat, N, n_inact, n_act, nbins=20, seed=1234567,

           start='uniform', verbose=False):

       m_ = MATERIALS(mat)

       nu, SIG_T, SIG_F, SIG_S = m_['nu'], m_['st'], m_['sf'], m_['ss']

       GEN_FLUX.clear()

       r = LCG48(seed)

       p_s = SIG_S / SIG_T

       p_f = (SIG_S + SIG_F) / SIG_T

       k_coll_per = nu \* SIG_F / SIG_T

       a = size

       def iso_dir():

           mu = 2.0 \* r.next() - 1.0

           if geom == 'slab':

               return (mu,)

           phi = 2.0 * math.pi * r.next()

           st = math.sqrt(max(0.0, 1.0 - mu \* mu))

           return (st * math.cos(phi), st * math.sin(phi), mu)

       def bin_of(p):

           if geom == 'slab':

               return min(nbins - 1, int((p(0) + a) / (2 * a) * nbins))

           rr = math.sqrt(p(0)\*2 + p(1)\*2 + p(2)\*2)

           return min(nbins - 1, int(rr / a \* nbins))

       # ---- initial source -------------------------------------------------

       bank = []

       for _ in range(N):

           if geom == 'slab':

               x = a \* (2.0 \* r.next() - 1.0) if start == 'uniform' else 0.98 \* a

               bank.append((x,))

           else:

               rr = a * r.next() * (1.0 / 3.0)

               u = iso_dir()

               bank.append((rr \* u(0), rr \* u(1), rr \* u(2)))

       k_prev = 1.0

       ks, Hs = [], []

       flux = [0.0] \* nbins

       for gen in range(n_inact + n_act):

           new_bank = []

           k_sum = 0.0

           gflux = [0.0] \* nbins

           for site in bank:

               p = list(site)

               u = iso_dir()

               while True:

                   s = -math.log(r.next()) / SIG_T

                   if geom == 'slab':

                       db = (a - p(0)) / u(0) if u(0) > 0 else (

                           (-a - p(0)) / u(0) if u(0) < 0 else 1e30)

                   else:

                       b = p(0)\*u(0) + p(1)\*u(1) + p(2)\*u(2)

                       c = p(0)*2 + p(1)*2 + p(2)*2 - a * a

                       db = -b + math.sqrt(max(0.0, b \* b - c))

                   if s >= db:

                       break                                   # leakage

                   for i in range(len(p)):

                       p(i) += s \* u(i)

                   k_sum += k_coll_per                         # collision estimator

                   if gen >= n_inact:

                       b_ = bin_of(p)

                       flux[b_] += 1.0 / SIG_T                 # collision flux tally

                       gflux[b_] += 1.0 / SIG_T

                   xi = r.next()

                   if xi < p_s:                                # scatter

                       u = iso_dir()

                   elif xi < p_f:                              # fission

                       nn = int(nu / k_prev + r.next())

                       for _ in range(nn):

                           new_bank.append(tuple(p))

                       break

                   else:                                       # capture

                       break

           k_gen = k_sum / N

           if gen >= n_inact:

               GEN_FLUX.append([g_ / N for g_ in gflux])

           # Shannon entropy of the source (diagnostic of source convergence)

           cnt = (0) \* nbins

           for st in bank:

               cnt[bin_of(st)] += 1

           H = -sum((c_ / N) \* math.log2(c_ / N) for c_ in cnt if c_ > 0)

           ks.append(k_gen)

           Hs.append(H)

           if verbose:

               print(f"gen {gen:4d}  k = {k_gen:.6f}  H = {H:.4f}  bank = {len(new_bank)}")

           k_prev = k_gen

           # renormalise the bank to N sites

           M = len(new_bank)

           bank = [new_bank[int(r.next() \* M)] for _ in range(N)]

       act = ks[n_inact:]

       mean = sum(act) / n_act

       var = sum((k - mean) \* 2 for k in act) / (n_act - 1)

       return mean, math.sqrt(var / n_act), ks, Hs, flux


   if __name__ == '__main__':

       geom = sys.argv(1)

       size = float(sys.argv(2)); mat = sys.argv(3)

       N, ni, na = int(sys.argv(4)), int(sys.argv(5)), int(sys.argv(6))

       mean, sd, ks, Hs, flux = run(geom, size, mat, N, ni, na)

       print(f"{geom}  size={size}  mat={mat}  N={N}  inactive={ni}  active={na}")

       print(f"k_eff = {mean:.6f} +/- {sd:.6f}")

       print("first gens k:", " ".join(f"{k:.6f}" for k in ks[:5]))

       tot = sum(flux)

       print("flux shape:", " ".join(f"{f / tot \* len(flux):.4f}" for f in flux))

*Listing —* ``mc/mc_keff.f90``

::

   ! mc_keff.f90 -- analog one-group Monte Carlo k-eigenvalue (power iteration)

   ! Same algorithm and random-number order as mc_keff.py (see that file).

   ! build:  gfortran -O2 -ffp-contract=off rng_mod.f90 mc_keff.f90 -o mc_keff

   ! run  :  ./mc_keff slab 2.256751 PUb 2000 50 250

   program mc_keff

     use rng_mod

     implicit none

     real(dp) :: SIG_T, SIG_F, SIG_C, SIG_S

     character(len=8) :: mat

     real(dp), parameter :: PI = 3.141592653589793_dp

     integer, parameter :: NBINS = 20

     character(len=40) :: geom, arg

     real(dp) :: a, nu, p_s, p_f, kcp, k_prev, k_sum, k_gen, s, db, b, c, xi

     real(dp) :: mean, var, H, flux(NBINS), tot

     real(dp), allocatable :: bank(:,:), nbank(:,:), ks(:)

     real(dp) :: p(3), u(3), rr

     integer :: N, ni, na, nd, gen, i, j, nn, M, cnt(NBINS), maxbank

     logical :: done

     call get_command_argument(1, geom)

     call get_command_argument(2, arg); read(arg,\*) a

     call get_command_argument(3, mat)

     call set_material(mat, nu, SIG_F, SIG_C, SIG_S, SIG_T)

     call get_command_argument(4, arg); read(arg,\*) N

     call get_command_argument(5, arg); read(arg,\*) ni

     call get_command_argument(6, arg); read(arg,\*) na

     call rng_seed(1234567_i8)

     nd = 3; if (trim(geom) == 'slab') nd = 1

     p_s = SIG_S/SIG_T ; p_f = (SIG_S+SIG_F)/SIG_T ; kcp = nu\*SIG_F/SIG_T

     maxbank = 6\*N

     allocate(bank(3,N), nbank(3,maxbank), ks(ni+na))

     bank = 0.0_dp ; flux = 0.0_dp

     ! ---- initial source: uniform in the body ------------------------------

     do i = 1, N

        if (nd == 1) then

           bank(1,i) = a*(2.0_dp*rng() - 1.0_dp)

        else

           rr = a*rng()*(1.0_dp/3.0_dp)

           call iso_dir(u)

           bank(:,i) = rr\*u

        end if

     end do

     k_prev = 1.0_dp

     do gen = 1, ni+na

        M = 0 ; k_sum = 0.0_dp

        do i = 1, N

           p = bank(:,i)

           call iso_dir(u)

           done = .false.

           do while (.not. done)

              s = -log(rng())/SIG_T

              if (nd == 1) then

                 if (u(1) > 0.0_dp) then

                    db = (a - p(1))/u(1)

                 else if (u(1) < 0.0_dp) then

                    db = (-a - p(1))/u(1)

                 else

                    db = 1.0e30_dp

                 end if

              else

                 b = sum(p\*u) ; c = sum(p\*p) - a\*a

                 db = -b + sqrt(max(0.0_dp, b\*b - c))

              end if

              if (s >= db) exit                          ! leakage

              p(1:nd) = p(1:nd) + s\*u(1:nd)

              k_sum = k_sum + kcp                        ! collision estimator

              if (gen > ni) flux(bin_of(p)) = flux(bin_of(p)) + 1.0_dp/SIG_T

              xi = rng()

              if (xi < p_s) then                         ! scatter

                 call iso_dir(u)

              else if (xi < p_f) then                    ! fission

                 nn = int(nu/k_prev + rng())

                 do j = 1, nn

                    M = M + 1

                    if (M > maxbank) stop 'bank overflow'

                    nbank(:,M) = p

                 end do

                 done = .true.

              else                                       ! capture

                 done = .true.

              end if

           end do

        end do

        k_gen = k_sum/real(N,dp)

        cnt = 0

        do i = 1, N

           cnt(bin_of(bank(:,i))) = cnt(bin_of(bank(:,i))) + 1

        end do

        H = 0.0_dp

        do j = 1, NBINS

           if (cnt(j) > 0) H = H - (real(cnt(j),dp)/N)\*log(real(cnt(j),dp)/N)/log(2.0_dp)

        end do

        ks(gen) = k_gen

        k_prev = k_gen

        do i = 1, N                                     ! renormalise bank to N

           bank(:,i) = nbank(:, int(rng()\*M) + 1)

        end do

     end do

     mean = sum(ks(ni+1:))/na

     var  = sum((ks(ni+1:) - mean)\*2)/(na - 1)

     write(\*,'(a,a,f10.6,a,a)') trim(geom), '  size=', a, '  mat=', trim(mat)

     write(\*,'(a,f10.6,a,f10.6)') 'k_eff = ', mean, ' +/- ', sqrt(var/na)

     write(\*,'(a,5f10.6)') 'first gens k:', ks(1:5)

     tot = sum(flux)

     write(*,'(a,20f8.4)') 'flux shape:', flux/tot*NBINS

   contains

     subroutine set_material(name, nu, sf, sc, ss, st)

       ! Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)

       character(len=\*), intent(in) :: name

       real(dp), intent(out) :: nu, sf, sc, ss, st

       st = 0.32640_dp

       select case (trim(name))

       case ('PUa') ; nu = 3.24_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp

       case ('PUb') ; nu = 2.84_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp

       case ('Ua')  ; nu = 2.70_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp

       case ('Ub')  ; nu = 2.797101_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp

       case default ; stop 'unknown material'

       end select

     end subroutine set_material

     subroutine iso_dir(v)

       real(dp), intent(out) :: v(3)

       real(dp) :: mu, phi, st

       mu = 2.0_dp\*rng() - 1.0_dp

       if (nd == 1) then

          v = (/ mu, 0.0_dp, 0.0_dp /)

       else

          phi = 2.0_dp*PI*rng()

          st = sqrt(max(0.0_dp, 1.0_dp - mu\*mu))

          v = (/ st*cos(phi), st*sin(phi), mu /)

       end if

     end subroutine iso_dir

     integer function bin_of(q)

       real(dp), intent(in) :: q(3)

       if (nd == 1) then

          bin_of = min(NBINS, int((q(1)+a)/(2.0_dp*a)*NBINS) + 1)

       else

          bin_of = min(NBINS, int(sqrt(sum(q*q))/a*NBINS) + 1)

       end if

     end function bin_of

   end program mc_keff

*Listing —* ``mc/mc_fixed.py``

::

   #!/usr/bin/env python3

   """mc_fixed.py -- fixed-source Monte Carlo: beam transmission through a slab.

   A unit beam strikes a homogeneous slab 0 < x < T normally (mu = 1).

   Units: Sig_t = 1 (distances in mean free paths), scattering ratio c.

   Tallies: transmission probability Tr and reflection probability Rf.

   mode 'analog'  : survive a collision with probability c (one xi).

   mode 'implicit': implicit capture (survival biasing): w <- c\*w at every

                    collision, Russian roulette when w < W_LOW

                    (Lewis & Miller Sec. 7-6; Lux & Koblinger Ch. 6).

   Exact check for c = 0:  Tr = exp(-T).

   usage: python3 mc_fixed.py 2.0 0.9 100000 analog

   """

   import math

   import sys

   from rng import LCG48

   W_LOW, W_SURV = 0.1, 0.5


   def run(T, c, N, mode='analog', seed=987654321):

       r = LCG48(seed)

       s1t = s2t = s1r = s2r = 0.0

       for _ in range(N):

           x, mu, w = 0.0, 1.0, 1.0

           tr = rf = 0.0

           while True:

               s = -math.log(r.next())

               xn = x + s \* mu

               if xn >= T:

                   tr = w

                   break

               if xn <= 0.0:

                   rf = w

                   break

               x = xn

               if mode == 'analog':

                   if r.next() >= c:

                       break                       # absorbed

               else:

                   w \*= c                          # survival biasing

                   if w < W_LOW:                   # Russian roulette

                       if r.next() < w / W_SURV:

                           w = W_SURV

                       else:

                           break

               mu = 2.0 \* r.next() - 1.0           # isotropic scattering

           s1t += tr; s2t += tr \* tr

           s1r += rf; s2r += rf \* rf

       mt, mr = s1t / N, s1r / N

       st = math.sqrt(max(0.0, (s2t / N - mt \* mt) / (N - 1)))

       sr = math.sqrt(max(0.0, (s2r / N - mr \* mr) / (N - 1)))

       return mt, st, mr, sr


   if __name__ == '__main__':

       T, c, N = float(sys.argv(1)), float(sys.argv(2)), int(sys.argv(3))

       mode = sys.argv(4) if len(sys.argv) > 4 else 'analog'

       mt, st, mr, sr = run(T, c, N, mode)

       print(f"T={T} c={c} N={N} mode={mode}")

       print(f"transmission = {mt:.6f} +/- {st:.6f}")

       print(f"reflection   = {mr:.6f} +/- {sr:.6f}")

       if c == 0.0:

           print(f"exact Tr     = {math.exp(-T):.6f}")

*Listing —* ``mc/mc_fixed.f90``

::

   ! mc_fixed.f90 -- fixed-source MC beam transmission through a slab

   ! Same algorithm and random-number order as mc_fixed.py.

   ! build: gfortran -O2 -ffp-contract=off rng_mod.f90 mc_fixed.f90 -o mc_fixed

   ! run  : ./mc_fixed 2.0 0.9 100000 analog

   program mc_fixed

     use rng_mod

     implicit none

     real(dp), parameter :: W_LOW = 0.1_dp, W_SURV = 0.5_dp

     character(len=40) :: arg, mode

     real(dp) :: T, c, x, xn, mu, w, s, tr, rf, s1t, s2t, s1r, s2r, mt, mr, st, sr

     integer :: N, h

     call get_command_argument(1, arg); read(arg,\*) T

     call get_command_argument(2, arg); read(arg,\*) c

     call get_command_argument(3, arg); read(arg,\*) N

     mode = 'analog'

     if (command_argument_count() > 3) call get_command_argument(4, mode)

     call rng_seed(987654321_i8)

     s1t = 0; s2t = 0; s1r = 0; s2r = 0

     do h = 1, N

        x = 0.0_dp ; mu = 1.0_dp ; w = 1.0_dp ; tr = 0.0_dp ; rf = 0.0_dp

        do

           s  = -log(rng())

           xn = x + s\*mu

           if (xn >= T)   then ; tr = w ; exit ; end if

           if (xn <= 0.0_dp) then ; rf = w ; exit ; end if

           x = xn

           if (trim(mode) == 'analog') then

              if (rng() >= c) exit                     ! absorbed

           else

              w = w\*c                                  ! survival biasing

              if (w < W_LOW) then                      ! Russian roulette

                 if (rng() < w/W_SURV) then

                    w = W_SURV

                 else

                    exit

                 end if

              end if

           end if

           mu = 2.0_dp\*rng() - 1.0_dp                  ! isotropic scattering

        end do

        s1t = s1t + tr ; s2t = s2t + tr\*tr

        s1r = s1r + rf ; s2r = s2r + rf\*rf

     end do

     mt = s1t/N ; mr = s1r/N

     st = sqrt(max(0.0_dp, (s2t/N - mt\*mt)/(N-1)))

     sr = sqrt(max(0.0_dp, (s2r/N - mr\*mr)/(N-1)))

     write(\*,'(a,f6.3,a,f6.3,a,i9,2a)') 'T=', T, ' c=', c, ' N=', N, ' mode=', trim(mode)

     write(\*,'(a,f10.6,a,f10.6)') 'transmission = ', mt, ' +/- ', st

     write(\*,'(a,f10.6,a,f10.6)') 'reflection   = ', mr, ' +/- ', sr

     if (c == 0.0_dp) write(\*,'(a,f10.6)') 'exact Tr     = ', exp(-T)

   end program mc_fixed

*Listing —* ``mc/vmc_h.py``

::

   #!/usr/bin/env python3

   """vmc_h.py -- variational Monte Carlo for the hydrogen ground state.

   Atomic units (hbar = m_e = e = 1): H = -1/2 nabla^2 - 1/r,  E_1 = -1/2 hartree.

   Trial function  psi_a(r) = exp(-alpha r).

   Local energy    E_L(r)   = (H psi)/psi = -alpha^2/2 + (alpha - 1)/r.

   Exact variational energy E(alpha) = alpha^2/2 - alpha   (minimum -1/2 at alpha=1,

   where psi_a is the exact eigenfunction and Var(E_L) = 0: zero-variance property).

   Sampling of psi^2 by the Metropolis (M(RT)^2) algorithm

   (Metropolis et al. 1953; Kalos & Whitlock 2008, Secs. 3.7 and 8.1):

     trial move  r' = r + delta\*(xi - 1/2) in each Cartesian direction,

     accept with probability min(1, |psi(r')|^2 / |psi(r)|^2).

   Errors from blocking (batch means) because successive samples are correlated.

   usage: python3 vmc_h.py 0.9 1.0 200000 20000 50

          (alpha, step delta, n_steps, n_equil, n_blocks)

   """

   import math

   import sys

   from rng import LCG48


   def run(alpha, delta, n_steps, n_eq, n_blocks, seed=24680):

       r = LCG48(seed)

       x, y, z = 0.5, 0.5, 0.5

       rr = math.sqrt(x\*x + y\*y + z\*z)

       acc = 0

       samples = []

       for step in range(n_eq + n_steps):

           xn = x + delta \* (r.next() - 0.5)

           yn = y + delta \* (r.next() - 0.5)

           zn = z + delta \* (r.next() - 0.5)

           rn = math.sqrt(xn\*xn + yn\*yn + zn\*zn)

           ratio = math.exp(-2.0 * alpha * (rn - rr))     # |psi(r')|^2/|psi(r)|^2

           if r.next() < ratio:

               x, y, z, rr = xn, yn, zn, rn

               if step >= n_eq:

                   acc += 1

           if step >= n_eq:

               samples.append(-0.5 * alpha * alpha + (alpha - 1.0) / rr)

       n = len(samples)

       mean = sum(samples) / n

       var = sum((e - mean) \* 2 for e in samples) / (n - 1)

       bs = n // n_blocks

       bm = [sum(samples[i*bs:(i+1)*bs]) / bs for i in range(n_blocks)]

       bmean = sum(bm) / n_blocks

       berr = math.sqrt(sum((b - bmean) * 2 for b in bm) / (n_blocks * (n_blocks - 1)))

       naive = math.sqrt(var / n)

       return mean, berr, naive, var, acc / n_steps, samples


   if __name__ == '__main__':

       alpha, delta = float(sys.argv(1)), float(sys.argv(2))

       ns, neq, nb = int(sys.argv(3)), int(sys.argv(4)), int(sys.argv(5))

       mean, berr, naive, var, acc, _ = run(alpha, delta, ns, neq, nb)

       print(f"alpha={alpha} delta={delta} steps={ns}")

       print(f"E_var   = {mean:.6f} +/- {berr:.6f} (blocking)   naive +/- {naive:.6f}")

       print(f"exact   = {alpha\*alpha/2 - alpha:.6f}   Var(E_L) = {var:.6f}   acceptance = {acc:.3f}")

*Listing —* ``mc/vmc_h.f90``

::

   ! vmc_h.f90 -- variational Monte Carlo for the hydrogen ground state

   ! Same algorithm and random-number order as vmc_h.py (see that file).

   ! build: gfortran -O2 -ffp-contract=off rng_mod.f90 vmc_h.f90 -o vmc_h

   ! run  : ./vmc_h 0.9 1.0 200000 20000 50

   program vmc_h

     use rng_mod

     implicit none

     character(len=40) :: arg

     real(dp) :: alpha, delta, x, y, z, rr, xn, yn, zn, rn, ratio, mean, var, el

     real(dp) :: bmean, berr, naive, s1, s2

     real(dp), allocatable :: samples(:), bm(:)

     integer :: ns, neq, nb, step, acc, n, bs, i

     call get_command_argument(1, arg); read(arg,\*) alpha

     call get_command_argument(2, arg); read(arg,\*) delta

     call get_command_argument(3, arg); read(arg,\*) ns

     call get_command_argument(4, arg); read(arg,\*) neq

     call get_command_argument(5, arg); read(arg,\*) nb

     call rng_seed(24680_i8)

     allocate(samples(ns), bm(nb))

     x = 0.5_dp; y = 0.5_dp; z = 0.5_dp

     rr = sqrt(x\*x + y\*y + z\*z) ; acc = 0 ; n = 0

     do step = 0, neq + ns - 1

        xn = x + delta\*(rng() - 0.5_dp)

        yn = y + delta\*(rng() - 0.5_dp)

        zn = z + delta\*(rng() - 0.5_dp)

        rn = sqrt(xn\*xn + yn\*yn + zn\*zn)

        ratio = exp(-2.0_dp*alpha*(rn - rr))         ! |psi(r')|^2/|psi(r)|^2

        if (rng() < ratio) then

           x = xn; y = yn; z = zn; rr = rn

           if (step >= neq) acc = acc + 1

        end if

        if (step >= neq) then

           n = n + 1

           samples(n) = -0.5_dp*alpha*alpha + (alpha - 1.0_dp)/rr   ! local energy

        end if

     end do

     mean = sum(samples)/n

     var  = sum((samples - mean)\*2)/(n - 1)

     bs = n/nb

     do i = 1, nb

        bm(i) = sum(samples((i-1)*bs+1:i*bs))/bs

     end do

     bmean = sum(bm)/nb

     berr  = sqrt(sum((bm - bmean)*2)/(nb*(nb - 1)))

     naive = sqrt(var/n)

     write(\*,'(a,f6.3,a,f6.3,a,i9)') 'alpha=', alpha, ' delta=', delta, ' steps=', ns

     write(\*,'(a,f10.6,a,f10.6,a,f10.6)') 'E_var   = ', mean, ' +/- ', berr, &

          ' (blocking)   naive +/- ', naive

     write(*,'(a,f10.6,a,f10.6,a,f6.3)') 'exact   = ', alpha*alpha/2 - alpha, &

          '   Var(E_L) = ', var, '   acceptance = ', real(acc,dp)/ns

   end program vmc_h

C.2 Deterministic (Chapter 2 and Appendix B)
--------------------------------------------

*Listing —* ``det/sn_slab.py``

::

   #!/usr/bin/env python3

   """sn_slab.py -- one-group discrete-ordinates (S_N) solver in slab geometry.

     mu dpsi/dx + Sig_t psi = (Sig_s phi + Q)/2 ,   phi = sum_n w_n psi_n ,  sum w_n = 2

   Angle   : Gauss-Legendre S_N quadrature (nodes = roots of P_N, Newton iteration)

   Space   : diamond difference (DD), optional set-to-zero negative-flux fix-up

   Inner   : source iteration (SI), optional (inconsistent) diffusion synthetic

             acceleration (DSA) with a cell-centred diffusion correction

   Outer   : power iteration for the k-eigenvalue

   Beam    : first-collision source for a normally incident beam

   References: Lewis & Miller (1984) Secs. 2-4, 3-2, 3-3, 3-5;

               Adams & Larsen (2002) Secs. 2-3.

   usage:

     python3 sn_slab.py keff  2.256751 16 200 gl PUb    (half-thickness, N, cells, gl|dgl, material)

     python3 sn_slab.py beam  2.0 0.9 16 200              (T (mfp), c, N, cells)

     python3 sn_slab.py fixed 100 0.99 8 1000 dsa         (L (mfp), c, N, cells, si|dsa)

   """

   import math

   import sys

   MATERIALS = {   # Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)

       'PUa': dict(nu=3.24, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),

       'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),

       'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),

       'Ub':  dict(nu=2.797101, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),

   }


   # ---------------------------------------------------------------- quadrature

   def gauss_legendre(N):

       """Nodes/weights on [-1,1] by Newton iteration on P_N (recurrence 18.9.1 of DLMF)."""

       mu, w = [0.0] * N, [0.0] * N

       for i in range(N):

           x = math.cos(math.pi \* (i + 0.75) / (N + 0.5))     # initial guess

           for _ in range(100):

               p0, p1 = 1.0, x

               for n in range(2, N + 1):

                   p0, p1 = p1, ((2 * n - 1) * x * p1 - (n - 1) * p0) / n

               dp = N \* (x \* p1 - p0) / (x \* x - 1.0)

               dx = p1 / dp

               x -= dx

               if abs(dx) < 1e-15:

                   break

           mu(i) = x

           w(i) = 2.0 / ((1.0 - x \* x) \* dp \* dp)

       order = sorted(range(N), key=lambda k: mu(k))

       return [mu(k) for k in order], [w(k) for k in order]


   def double_gauss(N):

       """Double-Gauss (DP_{N/2-1}) set: Gauss-Legendre of order N/2 on each half-range

       [-1,0] and [0,1]; integrates half-range moments exactly (Lewis & Miller Sec. 3-2)."""

       m, w = gauss_legendre(N // 2)

       pos = [0.5 \* (x + 1.0) for x in m]

       wp = [0.5 \* v for v in w]

       return [-x for x in reversed(pos)] + pos, list(reversed(wp)) + wp


   def quadrature(N, kind='gl'):

       return double_gauss(N) if kind == 'dgl' else gauss_legendre(N)


   # ---------------------------------------------------------------- transport sweep

   def sweep(nx, dx, sig_t, q_ang, mu, w, left_bc, fixup=False):

       """One DD sweep.  q_ang(i) = total isotropic angular source in cell i.

       Returns cell scalar flux, edge scalar flux, right-going current at x=L,

       left-going current at x=0 and number of negative fluxes encountered."""

       N = len(mu)

       phi = [0.0] \* nx

       phie = [0.0] \* (nx + 1)

       psi_left_out = [0.0] \* N

       nneg = 0

       J_right = J_left = 0.0

       # mu < 0 : right -> left (vacuum at x = L)

       for n in range(N // 2):

           am = abs(mu(n))

           c2 = 2.0 \* am / dx

           pin = 0.0

           phie(nx) += w(n) \* pin

           for i in range(nx - 1, -1, -1):

               pc = (q_ang(i) + c2 \* pin) / (sig_t + c2)

               pout = 2.0 \* pc - pin

               if pout < 0.0:

                   nneg += 1

                   if fixup:

                       pout = 0.0

                       pc = (q_ang(i) + am \* pin / dx) / sig_t

               phi(i) += w(n) \* pc

               phie(i) += w(n) \* pout

               pin = pout

           psi_left_out(n) = pin

           J_left += w(n) * am * pin

       # mu > 0 : left -> right

       for n in range(N // 2, N):

           am = mu(n)

           c2 = 2.0 \* am / dx

           pin = psi_left_out[N - 1 - n] if left_bc == 'reflect' else 0.0

           phie(0) += w(n) \* pin

           for i in range(nx):

               pc = (q_ang(i) + c2 \* pin) / (sig_t + c2)

               pout = 2.0 \* pc - pin

               if pout < 0.0:

                   nneg += 1

                   if fixup:

                       pout = 0.0

                       pc = (q_ang(i) + am \* pin / dx) / sig_t

               phi(i) += w(n) \* pc

               phie[i + 1] += w(n) \* pout

               pin = pout

           J_right += w(n) * am * pin

       return phi, phie, J_right, J_left, nneg


   # ---------------------------------------------------------------- diffusion (DSA)

   def thomas(a, b, c, d):

       n = len(d)

       cp, dp = [0.0] * n, [0.0] * n

       cp(0), dp(0) = c(0) / b(0), d(0) / b(0)

       for i in range(1, n):

           m = b(i) - a(i) \* cp[i - 1]

           cp(i) = c(i) / m if i < n - 1 else 0.0

           dp(i) = (d(i) - a(i) \* dp[i - 1]) / m

       x = [0.0] \* n

       x[-1] = dp[-1]

       for i in range(n - 2, -1, -1):

           x(i) = dp(i) - cp(i) \* x[i + 1]

       return x


   def diffusion_correction(nx, dx, sig_t, sig_a, R, left_bc):

       """Solve -d/dx D df/dx + Sig_a f = R, cell-centred FD, Marshak vacuum BC."""

       D = 1.0 / (3.0 \* sig_t)

       cc = D / dx \* 2

       a, b, c = [-cc] * nx, [2 * cc + sig_a] * nx, [-cc] * nx

       gb = (2.0 \* D / dx) \* 0.5 / (0.5 + 2.0 \* D / dx) / dx   # vacuum-boundary leakage coeff

       b[-1] = cc + sig_a + gb

       b(0) = (cc + sig_a) if left_bc == 'reflect' else (cc + sig_a + gb)

       a(0) = 0.0

       c[-1] = 0.0

       return thomas(a, b, c, R)


   # ---------------------------------------------------------------- solvers

   def source_iteration(nx, dx, sig_t, sig_s, S, mu, w, left_bc='vacuum',

                        dsa=False, tol=1e-10, maxit=100000, fixup=False):

       """Inner iterations for a fixed isotropic source S (per cell).

       Returns phi, phie, J_right, J_left, iterations, spectral radius estimate."""

       phi = [0.0] \* nx

       err_old, rho = None, 0.0

       for it in range(1, maxit + 1):

           q = [0.5 * (sig_s * phi(i) + S(i)) for i in range(nx)]

           phih, phie, Jr, Jl, _ = sweep(nx, dx, sig_t, q, mu, w, left_bc, fixup)

           if dsa:

               R = [sig_s \* (phih(i) - phi(i)) for i in range(nx)]

               f = diffusion_correction(nx, dx, sig_t, sig_t - sig_s, R, left_bc)

               phin = [phih(i) + f(i) for i in range(nx)]

           else:

               phin = phih

           err = max(abs(phin(i) - phi(i)) for i in range(nx))

           if err_old is not None and err_old > 0:

               rho = err / err_old

           err_old = err

           phi = phin

           scale = max(abs(v) for v in phi) or 1.0

           if err < tol \* scale:

               break

       return phi, phie, Jr, Jl, it, rho


   def power_iteration(nx, dx, sig_t, sig_s, nusig_f, mu, w, left_bc='reflect',

                       tol=1e-10, dsa=False):

       phi = [1.0] \* nx

       k = 1.0

       outer = inner = 0

       for outer in range(1, 2000):

           S = [nusig_f \* phi(i) / k for i in range(nx)]

           phin, phie, _, _, it, _ = source_iteration(nx, dx, sig_t, sig_s, S, mu, w,

                                                       left_bc, dsa=dsa, tol=tol \* 0.1)

           inner += it

           kn = k \* sum(phin) / sum(phi)

           dk = abs(kn - k)

           k, phi = kn, phin

           if dk < tol and outer > 2:

               break

       return k, phi, phie, outer, inner


   def cell_avg_exp(x0, x1):

       return (math.exp(-x0) - math.exp(-x1)) / (x1 - x0)


   # ---------------------------------------------------------------- main

   if __name__ == '__main__':

       mode = sys.argv(1)

       if mode == 'keff':

           a, N, nx = float(sys.argv(2)), int(sys.argv(3)), int(sys.argv(4))

           kind = sys.argv(5) if len(sys.argv) > 5 else 'gl'

           mat = sys.argv(6) if len(sys.argv) > 6 else 'PUb'

           m_ = MATERIALS(mat)

           nu, sig_t, sig_s, sig_f = m_['nu'], m_['st'], m_['ss'], m_['sf']

           mu, w = quadrature(N, kind)

           dx = a / nx

           k, phi, phie, no, ni = power_iteration(nx, dx, sig_t, sig_s, nu \* sig_f, mu, w)

           print(f"S{N}-{kind}  cells={nx}  k_eff = {k:.8f}   outer={no} inner={ni}")

           ratios = []

           for f in (0.25, 0.5, 0.75, 1.0):

               j = f \* nx

               jl = int(j)

               val = phie(jl) if jl == j else phie(jl) + (j - jl) \* (phie[jl + 1] - phie(jl))

               ratios.append(val / phie(0))

           print("phi(r)/phi(0) at r/rc = .25 .5 .75 1 :", " ".join(f"{v:.7f}" for v in ratios))

       elif mode == 'beam':

           T, c, N, nx = float(sys.argv(2)), float(sys.argv(3)), int(sys.argv(4)), int(sys.argv(5))

           mu, w = gauss_legendre(N)

           dx = T / nx

           S = [c \* cell_avg_exp(i \* dx, (i + 1) \* dx) for i in range(nx)]   # first-collision source

           phi, phie, Jr, Jl, it, rho = source_iteration(nx, dx, 1.0, c, S, mu, w, 'vacuum')

           print(f"S{N} cells={nx}  transmission = {math.exp(-T) + Jr:.6f}  "

                 f"reflection = {Jl:.6f}  (SI its={it})")

       elif mode == 'fixed':

           L, c, N, nx = float(sys.argv(2)), float(sys.argv(3)), int(sys.argv(4)), int(sys.argv(5))

           dsa = len(sys.argv) > 6 and sys.argv(6) == 'dsa'

           mu, w = gauss_legendre(N)

           dx = L / nx

           phi, phie, Jr, Jl, it, rho = source_iteration(nx, dx, 1.0, c, [1.0] \* nx, mu, w,

                                                         'vacuum', dsa=dsa, tol=1e-8)

           print(f"S{N} cells={nx} c={c} {'DSA' if dsa else 'SI '}  iterations={it}  "

                 f"spectral radius ~ {rho:.4f}   phi(mid) = {phi[nx // 2]:.6f}")

*Listing —* ``det/sn_slab.f90``

::

   ! sn_slab.f90 -- one-group discrete-ordinates (S_N) solver in slab geometry

   ! Same algorithms as sn_slab.py: Gauss-Legendre / double-Gauss quadrature,

   ! diamond difference, source iteration (+ inconsistent DSA), power iteration,

   ! first-collision source for a normally incident beam.

   ! build: gfortran -O2 sn_slab.f90 -o sn_slab

   ! run  : ./sn_slab keff 2.256751 16 200 gl PUb

   !        ./sn_slab beam 2.0 0.9 16 200

   !        ./sn_slab fixed 100 0.99 8 1000 dsa

   module sn_mod

     implicit none

     integer, parameter :: dp = kind(1.0d0)

     real(dp), parameter :: PI = 3.141592653589793_dp

   contains

     subroutine set_material(name, nu, sf, sc, ss, st)

       ! Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)

       character(len=\*), intent(in) :: name

       real(dp), intent(out) :: nu, sf, sc, ss, st

       st = 0.32640_dp

       select case (trim(name))

       case ('PUa') ; nu = 3.24_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp

       case ('PUb') ; nu = 2.84_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp

       case ('Ua')  ; nu = 2.70_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp

       case ('Ub')  ; nu = 2.797101_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp

       case default ; stop 'unknown material'

       end select

     end subroutine set_material

     subroutine gauss_legendre(N, mu, w)

       integer, intent(in) :: N

       real(dp), intent(out) :: mu(N), w(N)

       real(dp) :: x, p0, p1, p2, dpn, dx, tm, tw

       integer :: i, j, n2, it

       do i = 1, N

          x = cos(PI\*(i - 1 + 0.75_dp)/(N + 0.5_dp))

          do it = 1, 100

             p0 = 1.0_dp ; p1 = x

             do n2 = 2, N

                p2 = ((2*n2 - 1)*x*p1 - (n2 - 1)*p0)/n2

                p0 = p1 ; p1 = p2

             end do

             dpn = N\*(x\*p1 - p0)/(x\*x - 1.0_dp)

             dx = p1/dpn ; x = x - dx

             if (abs(dx) < 1.0e-15_dp) exit

          end do

          mu(i) = x ; w(i) = 2.0_dp/((1.0_dp - x\*x)\*dpn\*dpn)

       end do

       do i = 1, N - 1                       ! sort ascending

          do j = i + 1, N

             if (mu(j) < mu(i)) then

                tm = mu(i); mu(i) = mu(j); mu(j) = tm

                tw = w(i);  w(i)  = w(j);  w(j)  = tw

             end if

          end do

       end do

     end subroutine gauss_legendre

     subroutine quadrature(N, kind, mu, w)

       integer, intent(in) :: N

       character(len=\*), intent(in) :: kind

       real(dp), intent(out) :: mu(N), w(N)

       real(dp) :: m(N/2), v(N/2)

       integer :: i, h

       if (trim(kind) == 'dgl') then          ! double-Gauss

          h = N/2

          call gauss_legendre(h, m, v)

          do i = 1, h

             mu(h + i) = 0.5_dp*(m(i) + 1.0_dp) ; w(h + i) = 0.5_dp*v(i)

             mu(h + 1 - i) = -mu(h + i)          ; w(h + 1 - i) = w(h + i)

          end do

       else

          call gauss_legendre(N, mu, w)

       end if

     end subroutine quadrature

     subroutine sweep(nx, dx, sig_t, q, N, mu, w, reflect, phi, phie, Jr, Jl)

       integer, intent(in) :: nx, N

       real(dp), intent(in) :: dx, sig_t, q(nx), mu(N), w(N)

       logical, intent(in) :: reflect

       real(dp), intent(out) :: phi(nx), phie(0:nx), Jr, Jl

       real(dp) :: pin, pout, pc, c2, am, psl(N)

       integer :: m, i

       phi = 0.0_dp ; phie = 0.0_dp ; Jr = 0.0_dp ; Jl = 0.0_dp ; psl = 0.0_dp

       do m = 1, N/2                         ! mu < 0, right -> left

          am = abs(mu(m)) ; c2 = 2.0_dp\*am/dx ; pin = 0.0_dp

          do i = nx, 1, -1

             pc = (q(i) + c2\*pin)/(sig_t + c2)

             pout = 2.0_dp\*pc - pin

             phi(i) = phi(i) + w(m)\*pc

             phie(i-1) = phie(i-1) + w(m)\*pout

             pin = pout

          end do

          psl(m) = pin ; Jl = Jl + w(m)*am*pin

       end do

       do m = N/2 + 1, N                     ! mu > 0, left -> right

          am = mu(m) ; c2 = 2.0_dp\*am/dx

          pin = 0.0_dp

          if (reflect) pin = psl(N + 1 - m)

          phie(0) = phie(0) + w(m)\*pin

          do i = 1, nx

             pc = (q(i) + c2\*pin)/(sig_t + c2)

             pout = 2.0_dp\*pc - pin

             phi(i) = phi(i) + w(m)\*pc

             phie(i) = phie(i) + w(m)\*pout

             pin = pout

          end do

          Jr = Jr + w(m)*am*pin

       end do

     end subroutine sweep

     subroutine thomas(n, a, b, c, d, x)

       integer, intent(in) :: n

       real(dp), intent(in) :: a(n), b(n), c(n), d(n)

       real(dp), intent(out) :: x(n)

       real(dp) :: cp(n), dpp(n), m

       integer :: i

       cp(1) = c(1)/b(1) ; dpp(1) = d(1)/b(1)

       do i = 2, n

          m = b(i) - a(i)\*cp(i-1)

          cp(i) = c(i)/m ; dpp(i) = (d(i) - a(i)\*dpp(i-1))/m

       end do

       x(n) = dpp(n)

       do i = n - 1, 1, -1

          x(i) = dpp(i) - cp(i)\*x(i+1)

       end do

     end subroutine thomas

     subroutine dsa_correction(nx, dx, sig_t, sig_a, R, reflect, f)

       integer, intent(in) :: nx

       real(dp), intent(in) :: dx, sig_t, sig_a, R(nx)

       logical, intent(in) :: reflect

       real(dp), intent(out) :: f(nx)

       real(dp) :: a(nx), b(nx), c(nx), D, cc, gb

       D = 1.0_dp/(3.0_dp*sig_t) ; cc = D/dx*2

       gb = (2.0_dp\*D/dx)\*0.5_dp/(0.5_dp + 2.0_dp\*D/dx)/dx

       a = -cc ; b = 2.0_dp\*cc + sig_a ; c = -cc

       b(nx) = cc + sig_a + gb

       if (reflect) then

          b(1) = cc + sig_a

       else

          b(1) = cc + sig_a + gb

       end if

       a(1) = 0.0_dp ; c(nx) = 0.0_dp

       call thomas(nx, a, b, c, R, f)

     end subroutine dsa_correction

     subroutine source_iteration(nx, dx, sig_t, sig_s, S, N, mu, w, reflect, dsa, tol, &

                                 phi, phie, Jr, Jl, its, rho)

       integer, intent(in) :: nx, N

       real(dp), intent(in) :: dx, sig_t, sig_s, S(nx), mu(N), w(N), tol

       logical, intent(in) :: reflect, dsa

       real(dp), intent(inout) :: phi(nx)

       real(dp), intent(out) :: phie(0:nx), Jr, Jl, rho

       integer, intent(out) :: its

       real(dp) :: q(nx), phih(nx), f(nx), err, err_old

       err_old = -1.0_dp ; rho = 0.0_dp ; phi = 0.0_dp

       do its = 1, 100000

          q = 0.5_dp*(sig_s*phi + S)

          call sweep(nx, dx, sig_t, q, N, mu, w, reflect, phih, phie, Jr, Jl)

          if (dsa) then

             call dsa_correction(nx, dx, sig_t, sig_t - sig_s, sig_s\*(phih - phi), reflect, f)

             phih = phih + f

          end if

          err = maxval(abs(phih - phi))

          if (err_old > 0.0_dp) rho = err/err_old

          err_old = err

          phi = phih

          if (err < tol\*max(maxval(abs(phi)), 1.0e-300_dp)) exit

       end do

     end subroutine source_iteration

   end module sn_mod

   program sn_slab

     use sn_mod

     implicit none

     character(len=40) :: mode, arg, kind

     real(dp) :: a, T, c, L, dx, k, kn, dk, Jr, Jl, rho, nu, frac, jj, val

     real(dp) :: SIG_T, SIG_S, SIG_F, SIG_C

     character(len=8) :: mat

     real(dp), allocatable :: mu(:), w(:), phi(:), phin(:), phie(:), S(:)

     integer :: N, nx, its, outer, inner, i, jlo

     logical :: dsa

     call get_command_argument(1, mode)

     select case (trim(mode))

     case ('keff')

        call get_command_argument(2, arg); read(arg,\*) a

        call get_command_argument(3, arg); read(arg,\*) N

        call get_command_argument(4, arg); read(arg,\*) nx

        kind = 'gl'; if (command_argument_count() > 4) call get_command_argument(5, kind)

        mat = 'PUb'; if (command_argument_count() > 5) call get_command_argument(6, mat)

        call set_material(mat, nu, SIG_F, SIG_C, SIG_S, SIG_T)

        allocate(mu(N), w(N), phi(nx), phin(nx), phie(0:nx), S(nx))

        call quadrature(N, kind, mu, w)

        dx = a/nx ; phi = 1.0_dp ; k = 1.0_dp ; inner = 0

        do outer = 1, 2000

           S = nu*SIG_F*phi/k

           call source_iteration(nx, dx, SIG_T, SIG_S, S, N, mu, w, .true., .false., &

                                 1.0e-11_dp, phin, phie, Jr, Jl, its, rho)

           inner = inner + its

           kn = k\*sum(phin)/sum(phi) ; dk = abs(kn - k)

           k = kn ; phi = phin

           if (dk < 1.0e-10_dp .and. outer > 2) exit

        end do

        write(\*,'(a,i0,a,a,a,i0,a,f12.8,a,i0,a,i0)') 'S', N, '-', trim(kind), '  cells=', nx, &

             '  k_eff = ', k, '   outer=', outer, ' inner=', inner

        write(\*,'(a)', advance='no') 'phi(r)/phi(0) at r/rc = .25 .5 .75 1 :'

        do i = 1, 4

           frac = 0.25_dp*i ; jj = frac*nx ; jlo = int(jj)

           if (real(jlo,dp) == jj) then

              val = phie(jlo)

           else

              val = phie(jlo) + (jj - jlo)\*(phie(jlo+1) - phie(jlo))

           end if

           write(\*,'(f10.7)', advance='no') val/phie(0)

        end do

        write(*,*)

     case ('beam')

        call get_command_argument(2, arg); read(arg,\*) T

        call get_command_argument(3, arg); read(arg,\*) c

        call get_command_argument(4, arg); read(arg,\*) N

        call get_command_argument(5, arg); read(arg,\*) nx

        allocate(mu(N), w(N), phi(nx), phie(0:nx), S(nx))

        call gauss_legendre(N, mu, w)

        dx = T/nx

        do i = 1, nx                         ! first-collision source

           S(i) = c\*(exp(-(i-1)\*dx) - exp(-i\*dx))/dx

        end do

        call source_iteration(nx, dx, 1.0_dp, c, S, N, mu, w, .false., .false., 1.0e-10_dp, &

                              phi, phie, Jr, Jl, its, rho)

        write(\*,'(a,i0,a,i0,a,f10.6,a,f10.6,a,i0,a)') 'S', N, ' cells=', nx, &

             '  transmission = ', exp(-T) + Jr, '  reflection = ', Jl, '  (SI its=', its, ')'

     case ('fixed')

        call get_command_argument(2, arg); read(arg,\*) L

        call get_command_argument(3, arg); read(arg,\*) c

        call get_command_argument(4, arg); read(arg,\*) N

        call get_command_argument(5, arg); read(arg,\*) nx

        dsa = .false.

        if (command_argument_count() > 5) then

           call get_command_argument(6, arg); dsa = (trim(arg) == 'dsa')

        end if

        allocate(mu(N), w(N), phi(nx), phie(0:nx), S(nx))

        call gauss_legendre(N, mu, w)

        dx = L/nx ; S = 1.0_dp

        call source_iteration(nx, dx, 1.0_dp, c, S, N, mu, w, .false., dsa, 1.0e-8_dp, &

                              phi, phie, Jr, Jl, its, rho)

        write(\*,'(a,i0,a,i0,a,f5.3,a,l1,a,i0,a,f7.4,a,f12.6)') 'S', N, ' cells=', nx, ' c=', c, &

             ' DSA=', dsa, '  iterations=', its, '  spectral radius ~ ', rho, &

             '   phi(mid) = ', phi(nx/2 + 1)

     end select

   end program sn_slab

*Listing —* ``det/diff1d.py``

::

   #!/usr/bin/env python3

   """diff1d.py -- one-group diffusion k-eigenvalue, slab or sphere, finite volume.

     -1/r^m d/dr ( r^m D dphi/dr ) + Sig_a phi = (1/k) nu Sig_f phi ,

     m = 0 (slab, symmetry at r = 0) or m = 2 (sphere),

     Marshak vacuum condition  phi/2 + D dphi/dr = 0  at the outer surface.

   Exact eigenvalue of this *diffusion* model (reference for the discretisation):

     slab   : phi = cos(Bx),     tan(B a) = 1/(2 D B)

     sphere : phi = sin(Br)/r,   1 - B R cot(B R) = R/(2D)

     k = nu Sig_f / (Sig_a + D B^2)        (Duderstadt & Hamilton 1976, Ch. 5)

   Eigen-spectrum (Python only): all k_n from the generalised eigenproblem

     A phi = (1/k) F phi  -> dominance ratio k_1/k_0 governs power-iteration speed.

   usage: python3 diff1d.py slab 2.256751 PUb 400

          python3 diff1d.py sphere 7.428998 Ua 400

   """

   import math

   import sys

   MATERIALS = {   # Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)

       'PUa': dict(nu=3.24, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),

       'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),

       'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),

       'Ub':  dict(nu=2.797101, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),

   }

   SIG_T = SIG_F = SIG_A = D = NU = None


   def set_material(name):

       global SIG_T, SIG_F, SIG_A, D, NU

       m = MATERIALS(name)

       SIG_T, SIG_F, SIG_A, NU = m['st'], m['sf'], m['sf'] + m['sc'], m['nu']

       D = 1.0 / (3.0 \* SIG_T)

       return NU


   def thomas(a, b, c, d):

       n = len(d)

       cp, dp = [0.0] * n, [0.0] * n

       cp(0), dp(0) = c(0) / b(0), d(0) / b(0)

       for i in range(1, n):

           m = b(i) - a(i) \* cp[i - 1]

           cp(i) = c(i) / m

           dp(i) = (d(i) - a(i) \* dp[i - 1]) / m

       x = [0.0] \* n

       x[-1] = dp[-1]

       for i in range(n - 2, -1, -1):

           x(i) = dp(i) - cp(i) \* x[i + 1]

       return x


   def build(geom, R, nx):

       h = R / nx

       m = 0 if geom == 'slab' else 2

       re = [i \* h for i in range(nx + 1)]

       area = [r \* m for r in re]                                  # (4 pi dropped)

       vol = [(re[i + 1] * (m + 1) - re(i) * (m + 1)) / (m + 1) for i in range(nx)]

       a, b, c = [0.0] \* nx, [0.0] \* nx, [0.0] \* nx

       for i in range(nx):

           b(i) = SIG_A \* vol(i)

           if i > 0:

               t = D \* area(i) / h

               a(i) = -t

               b(i) += t

           if i < nx - 1:

               t = D \* area[i + 1] / h

               c(i) = -t

               b(i) += t

       # Marshak vacuum: J = phi_s/2, phi_s from half-cell gradient

       g = (2.0 \* D / h) \* 0.5 / (0.5 + 2.0 \* D / h)

       b[-1] += g \* area(nx)

       return a, b, c, vol, h


   def power(geom, R, nu, nx, tol=1e-12):

       a, b, c, vol, h = build(geom, R, nx)

       phi = [1.0] \* nx

       k = 1.0

       for it in range(1, 100000):

           src = [nu \* SIG_F \* phi(i) \* vol(i) / k for i in range(nx)]

           phin = thomas(a, b, c, src)

           fo = sum(nu \* SIG_F \* phi(i) \* vol(i) for i in range(nx))

           fn = sum(nu \* SIG_F \* phin(i) \* vol(i) for i in range(nx))

           kn = k \* fn / fo

           if abs(kn - k) < tol:

               k, phi = kn, phin

               break

           k, phi = kn, phin

       return k, phi, it


   def exact(geom, R, nu):

       if geom == 'slab':

           f = lambda B: math.tan(B \* R) - 1.0 / (2 \* D \* B)

           lo, hi = 1e-9, math.pi / (2 \* R) - 1e-12

       else:

           f = lambda B: 1.0 - B \* R / math.tan(B \* R) - R / (2 \* D)

           lo, hi = 1e-9, math.pi / R - 1e-12

       for _ in range(200):

           mid = 0.5 \* (lo + hi)

           if f(lo) \* f(mid) <= 0:

               hi = mid

           else:

               lo = mid

       B = 0.5 \* (lo + hi)

       return nu \* SIG_F / (SIG_A + D \* B \* B), B


   def spectrum(geom, R, nu, nx, nmodes=4):

       import numpy as np

       a, b, c, vol, h = build(geom, R, nx)

       A = np.diag(b) + np.diag(a[1:], -1) + np.diag(c[:-1], 1)

       F = np.diag([nu * SIG_F * v for v in vol])

       lam, vec = np.linalg.eig(np.linalg.solve(A, F))

       idx = np.argsort(-lam.real)

       return lam.real(idx)[:nmodes], vec.real[:, idx][:, :nmodes]


   if __name__ == '__main__':

       geom, R, mat, nx = sys.argv(1), float(sys.argv(2)), sys.argv(3), int(sys.argv(4))

       nu = set_material(mat)

       k, phi, it = power(geom, R, nu, nx)

       ke, B = exact(geom, R, nu)

       print(f"{geom} R={R} mat={mat} cells={nx}: k_FV = {k:.8f}  k_exact(diffusion) = {ke:.8f}"

             f"  B = {B:.6f}  power its = {it}")

*Listing —* ``det/diff1d.f90``

::

   ! diff1d.f90 -- one-group diffusion k-eigenvalue, slab or sphere, finite volume

   ! Same discretisation, boundary condition and power iteration as diff1d.py.

   ! build: gfortran -O2 diff1d.f90 -o diff1d

   ! run  : ./diff1d sphere 7.428998 Ua 400

   program diff1d

     implicit none

     integer, parameter :: dp = kind(1.0d0)

     real(dp) :: SIG_T, SIG_F, SIG_C, SIG_S, SIG_A, D

     character(len=8) :: mat

     character(len=40) :: geom, arg

     real(dp) :: R, nu, h, t, g, k, kn, fo, fn, ke, Bk, lo, hi, mid

     real(dp), allocatable :: a(:), b(:), c(:), vol(:), area(:), phi(:), phin(:), src(:)

     integer :: nx, m, i, it

     call get_command_argument(1, geom)

     call get_command_argument(2, arg); read(arg,\*) R

     call get_command_argument(3, mat)

     call set_material(mat, nu, SIG_F, SIG_C, SIG_S, SIG_T)

     SIG_A = SIG_F + SIG_C ; D = 1.0_dp/(3.0_dp\*SIG_T)

     call get_command_argument(4, arg); read(arg,\*) nx

     allocate(a(nx), b(nx), c(nx), vol(nx), area(0:nx), phi(nx), phin(nx), src(nx))

     m = 2 ; if (trim(geom) == 'slab') m = 0

     h = R/nx

     do i = 0, nx

        area(i) = (i*h)*m

     end do

     do i = 1, nx

        vol(i) = (((i)*h)*(m+1) - ((i-1)*h)*(m+1))/(m+1)

     end do

     a = 0 ; b = 0 ; c = 0

     do i = 1, nx

        b(i) = SIG_A\*vol(i)

        if (i > 1)  then ; t = D\*area(i-1)/h ; a(i) = -t ; b(i) = b(i) + t ; end if

        if (i < nx) then ; t = D\*area(i)/h   ; c(i) = -t ; b(i) = b(i) + t ; end if

     end do

     g = (2.0_dp\*D/h)\*0.5_dp/(0.5_dp + 2.0_dp\*D/h)

     b(nx) = b(nx) + g\*area(nx)

     phi = 1.0_dp ; k = 1.0_dp

     do it = 1, 100000

        src = nu\*SIG_F\*phi\*vol/k

        call thomas(nx, a, b, c, src, phin)

        fo = sum(nu*SIG_F*phi*vol) ; fn = sum(nu*SIG_F*phin*vol)

        kn = k\*fn/fo

        if (abs(kn - k) < 1.0e-12_dp) then ; k = kn ; phi = phin ; exit ; end if

        k = kn ; phi = phin

     end do

     ! exact eigenvalue of the diffusion model by bisection

     lo = 1.0e-9_dp

     if (m == 0) then ; hi = acos(-1.0_dp)/(2\*R) - 1.0e-12_dp

     else             ; hi = acos(-1.0_dp)/R - 1.0e-12_dp ; end if

     do i = 1, 200

        mid = 0.5_dp\*(lo + hi)

        if (f(lo)\*f(mid) <= 0.0_dp) then ; hi = mid ; else ; lo = mid ; end if

     end do

     Bk = 0.5_dp*(lo + hi) ; ke = nu*SIG_F/(SIG_A + D*Bk*Bk)

     write(\*,'(a,a,f9.6,a,a,a,i0,a,f12.8,a,f12.8,a,f9.6,a,i0)') trim(geom), ' R=', R, &

          ' mat=', trim(mat), ' cells=', nx, ': k_FV = ', k, '  k_exact(diffusion) = ', ke, &

          '  B = ', Bk, '  power its = ', it

   contains

     subroutine set_material(name, nu, sf, sc, ss, st)

       ! Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)

       character(len=\*), intent(in) :: name

       real(dp), intent(out) :: nu, sf, sc, ss, st

       st = 0.32640_dp

       select case (trim(name))

       case ('PUa') ; nu = 3.24_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp

       case ('PUb') ; nu = 2.84_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp

       case ('Ua')  ; nu = 2.70_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp

       case ('Ub')  ; nu = 2.797101_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp

       case default ; stop 'unknown material'

       end select

     end subroutine set_material

     real(dp) function f(x)

       real(dp), intent(in) :: x

       if (m == 0) then

          f = tan(x\*R) - 1.0_dp/(2\*D\*x)

       else

          f = 1.0_dp - x\*R/tan(x\*R) - R/(2\*D)

       end if

     end function f

     subroutine thomas(n, aa, bb, cc, dd, x)

       integer, intent(in) :: n

       real(dp), intent(in) :: aa(n), bb(n), cc(n), dd(n)

       real(dp), intent(out) :: x(n)

       real(dp) :: cp(n), dq(n), mm

       integer :: j

       cp(1) = cc(1)/bb(1) ; dq(1) = dd(1)/bb(1)

       do j = 2, n

          mm = bb(j) - aa(j)\*cp(j-1)

          cp(j) = cc(j)/mm ; dq(j) = (dd(j) - aa(j)\*dq(j-1))/mm

       end do

       x(n) = dq(n)

       do j = n - 1, 1, -1

          x(j) = dq(j) - cp(j)\*x(j+1)

       end do

     end subroutine thomas

   end program diff1d

*Listing —* ``det/cp_slab.py``

::

   #!/usr/bin/env python3

   """cp_slab.py -- collision-probability (integral transport) k-eigenvalue, bare slab.

   (Illustrative solver for the survey section; Python only.)

   Integral form of the one-group equation with flat-flux regions i = 1..I:

      Sig_t V_j phi_j = sum_i P_ij V_i q_i ,     q_i = Sig_s phi_i + nu Sig_f phi_i / k

   P_ij = probability that a neutron born uniformly and isotropically in region i

   makes its next collision in region j.  Slab geometry, homogeneous medium,

   optical thicknesses tau_i (Lewis & Miller 1984, Sec. 5-3):

      P_ii = 1 - (1/tau_i) [ 1/2 - E3(tau_i) ]

      P_ij = (1/(2 tau_i)) [ E3(t) - E3(t+tau_i) - E3(t+tau_j) + E3(t+tau_i+tau_j) ] ,

             t = optical distance between the facing edges of i and j,

   E3 = exponential integral (DLMF 8.19).  Full slab -a..a, vacuum on both faces.

   usage: python3 cp_slab.py 2.872934 Ua 200

   """

   import sys

   import numpy as np

   from scipy.special import expn

   MATERIALS = {

       'PUb': dict(nu=2.84, sf=0.081600, sc=0.019584, ss=0.225216, st=0.32640),

       'Ua':  dict(nu=2.70, sf=0.065280, sc=0.013056, ss=0.248064, st=0.32640),

   }


   def cp_matrix(I, tau):

       P = np.zeros((I, I))

       E3 = lambda x: expn(3, x)

       for i in range(I):

           P[i, i] = 1.0 - (0.5 - E3(tau)) / tau

           for j in range(I):

               if j != i:

                   t = (abs(i - j) - 1) \* tau

                   P[i, j] = (E3(t) - 2 \* E3(t + tau) + E3(t + 2 \* tau)) / (2 \* tau)

       return P


   def keff(a, mat, I):

       m = MATERIALS(mat)

       h = 2 \* a / I

       tau = m['st'] \* h

       P = cp_matrix(I, tau)

       # Sig_t phi_j = sum_i P_ij (Sig_s + nuSig_f/k) phi_i   (equal volumes)

       A = m['st'] * np.eye(I) - m['ss'] * P.T

       F = m['nu'] * m['sf'] * P.T

       lam, vec = np.linalg.eig(np.linalg.solve(A, F))

       j = np.argmax(lam.real)

       phi = np.abs(vec[:, j].real)

       escape = 1.0 - P.sum(axis=1)                     # first-flight escape probability

       return lam.real(j), phi / phi.max(), escape, sorted(lam.real, reverse=True)[:3]


   if __name__ == '__main__':

       a, mat, I = float(sys.argv(1)), sys.argv(2), int(sys.argv(3))

       k, phi, esc, top = keff(a, mat, I)

       print(f"CP slab a={a} {mat} regions={I}: k_eff = {k:.8f}   k1/k0 = {top(1)/top(0):.5f}")

*Listing —* ``det/fd_hydrogen.py``

::

   #!/usr/bin/env python3

   """fd_hydrogen.py -- hydrogen radial eigenproblem by second-order finite differences.

   Atomic units.  u(r) = r R(r) satisfies (Griffiths 1995, Sec. 4.2)

      -1/2 u'' + [ l(l+1)/(2 r^2) - 1/r ] u = E u ,   u(0) = u(R_max) = 0.

   Grid r_i = i h (i = 1..N), h = R_max/(N+1).  3-point Laplacian ->

   symmetric tridiagonal matrix  H_ii = 1/h^2 + V_eff(r_i),  H_i,i+1 = -1/(2h^2).

   Eigenvalues -> E_n ; eigenvectors -> u_n(r_i), normalised  h \* sum u^2 = 1.

   Exact:  E_n = -1/(2 n^2),

           R_nl = sqrt((2/n)^3 (n-l-1)!/(2n (n+l)!)) e^{-r/n} (2r/n)^l L^{(2l+1)}_{n-l-1}(2r/n)

           with generalised Laguerre polynomials (DLMF 18.5.12 / recurrence 18.9.13).

   usage: python3 fd_hydrogen.py 0 60 2000      (l, R_max, N)

   """

   import math

   import sys

   import numpy as np

   from scipy.linalg import eigh_tridiagonal


   def laguerre(n, alpha, x):

       """Generalised Laguerre L_n^(alpha)(x) by the three-term recurrence (DLMF 18.9.13)."""

       if n == 0:

           return np.ones_like(x)

       l0, l1 = np.ones_like(x), 1.0 + alpha - x

       for k in range(1, n):

           l0, l1 = l1, ((2 \* k + alpha + 1 - x) \* l1 - (k + alpha) \* l0) / (k + 1)

       return l1


   def u_exact(n, l, r):

       norm = math.sqrt((2.0 / n) * 3 * math.factorial(n - l - 1) / (2 * n * math.factorial(n + l)))

       rho = 2.0 \* r / n

       return r * norm * np.exp(-r / n) * rho * l * laguerre(n - l - 1, 2 * l + 1, rho)


   def solve(l, Rmax, N, nev=4):

       h = Rmax / (N + 1)

       r = h \* np.arange(1, N + 1)

       d = 1.0 / h * 2 + l * (l + 1) / (2 * r * 2) - 1.0 / r

       e = -0.5 / h * 2 * np.ones(N - 1)

       E, U = eigh_tridiagonal(d, e, select='i', select_range=(0, nev - 1))

       U = U / np.sqrt(h)                                   # h \* sum u^2 = 1

       for j in range(nev):                                 # sign convention: u > 0 near origin

           if U[np.argmax(np.abs(U[: max(3, N // 50), j])), j] < 0:

               U[:, j] \*= -1

       return r, h, E, U


   if __name__ == '__main__':

       l, Rmax, N = int(sys.argv(1)), float(sys.argv(2)), int(sys.argv(3))

       r, h, E, U = solve(l, Rmax, N)

       print(f"l={l} R_max={Rmax} N={N} h={h:.5f}")

       for j, Ej in enumerate(E):

           n = j + l + 1

           ue = u_exact(n, l, r)

           print(f"n={n}: E_FD = {Ej:.8f}  exact = {-0.5 / n*2:.8f}  err = {Ej + 0.5 / n*2:.3e}"

                 f"  norm = {h * np.sum(U[:, j]*2):.10f}  ||u-u_ex||_2 = {math.sqrt(h * np.sum((U[:, j] - ue)*2)):.3e}")

       O = h \* U.T @ U

       print(f"max |<u_i|u_j>| (i != j) = {np.max(np.abs(O - np.diag(np.diag(O)))):.3e}")

*Listing —* ``det/fd_hydrogen.f90``

::

   ! fd_hydrogen.f90 -- hydrogen radial eigenproblem by second-order finite differences

   ! Same matrix as fd_hydrogen.py.  Eigenvalues by Sturm-sequence bisection,

   ! eigenvectors by inverse iteration (no LAPACK needed).

   ! build: gfortran -O2 fd_hydrogen.f90 -o fd_hydrogen

   ! run  : ./fd_hydrogen 0 60 2000

   program fd_hydrogen

     implicit none

     integer, parameter :: dp = kind(1.0d0), NEV = 4

     character(len=40) :: arg

     real(dp), allocatable :: r(:), d(:), u(:,:), ue(:)

     real(dp) :: Rmax, h, eoff, E(NEV), lo, hi, mid, ov, maxov

     integer :: l, N, i, j, k, nq

     call get_command_argument(1, arg); read(arg,\*) l

     call get_command_argument(2, arg); read(arg,\*) Rmax

     call get_command_argument(3, arg); read(arg,\*) N

     allocate(r(N), d(N), u(N,NEV), ue(N))

     h = Rmax/(N + 1)

     do i = 1, N

        r(i) = i\*h

        d(i) = 1.0_dp/h*2 + l*(l+1)/(2.0_dp*r(i)*2) - 1.0_dp/r(i)

     end do

     eoff = -0.5_dp/h\*2

     do j = 1, NEV                       ! j-th smallest eigenvalue by bisection

        lo = -1.0_dp ; hi = 1.0_dp

        do k = 1, 200

           mid = 0.5_dp\*(lo + hi)

           if (count_below(mid) >= j) then ; hi = mid ; else ; lo = mid ; end if

        end do

        E(j) = 0.5_dp\*(lo + hi)

        call inverse_iteration(E(j) + 1.0e-10_dp, u(:,j))

     end do

     write(\*,'(a,i0,a,f6.1,a,i0,a,f8.5)') 'l=', l, ' R_max=', Rmax, ' N=', N, ' h=', h

     do j = 1, NEV

        nq = j + l

        call u_exact(nq, l, ue)

        if (sum(u(1:max(3,N/50),j)) < 0.0_dp) u(:,j) = -u(:,j)

        write(\*,'(a,i0,a,f12.8,a,f12.8,a,es10.3,a,f13.10,a,es10.3)') 'n=', nq, ': E_FD = ', E(j), &

             '  exact = ', -0.5_dp/nq*2, '  err = ', E(j) + 0.5_dp/nq*2, '  norm = ', &

             h*sum(u(:,j)*2), '  ||u-u_ex||_2 = ', sqrt(h*sum((u(:,j) - ue)*2))

     end do

     maxov = 0.0_dp

     do i = 1, NEV

        do j = i + 1, NEV

           ov = h*sum(u(:,i)*u(:,j)) ; maxov = max(maxov, abs(ov))

        end do

     end do

     write(\*,'(a,es10.3)') 'max |<u_i|u_j>| (i != j) = ', maxov

   contains

     integer function count_below(x)      ! Sturm count: # eigenvalues < x

       real(dp), intent(in) :: x

       real(dp) :: q

       integer :: m

       count_below = 0 ; q = d(1) - x

       if (q < 0.0_dp) count_below = 1

       do m = 2, N

          if (q == 0.0_dp) q = 1.0e-300_dp

          q = (d(m) - x) - eoff\*eoff/q

          if (q < 0.0_dp) count_below = count_below + 1

       end do

     end function count_below

     subroutine inverse_iteration(shift, v)

       real(dp), intent(in) :: shift

       real(dp), intent(out) :: v(N)

       real(dp) :: cp(N), dq(N), m, b1

       integer :: it, i2

       v = 1.0_dp

       do it = 1, 5                       ! solve (H - shift) w = v by Thomas

          b1 = d(1) - shift

          cp(1) = eoff/b1 ; dq(1) = v(1)/b1

          do i2 = 2, N

             m = (d(i2) - shift) - eoff\*cp(i2-1)

             cp(i2) = eoff/m ; dq(i2) = (v(i2) - eoff\*dq(i2-1))/m

          end do

          v(N) = dq(N)

          do i2 = N - 1, 1, -1

             v(i2) = dq(i2) - cp(i2)\*v(i2+1)

          end do

          v = v/sqrt(h*sum(v*v))

       end do

     end subroutine inverse_iteration

     subroutine u_exact(nn, ll, out)       ! u = r R_nl, Laguerre by DLMF 18.9.13

       integer, intent(in) :: nn, ll

       real(dp), intent(out) :: out(N)

       real(dp) :: alpha, norm, rho, l0, l1, l2

       integer :: i3, kk, p

       alpha = 2\*ll + 1 ; p = nn - ll - 1

       norm = sqrt((2.0_dp/nn)*3*gamma(real(p+1,dp))/(2.0_dp*nn*gamma(real(nn+ll+1,dp))))

       do i3 = 1, N

          rho = 2.0_dp\*r(i3)/nn

          l0 = 1.0_dp ; l1 = 1.0_dp + alpha - rho

          if (p == 0) then

             l1 = 1.0_dp

          else

             do kk = 1, p - 1

                l2 = ((2\*kk + alpha + 1 - rho)\*l1 - (kk + alpha)\*l0)/(kk + 1)

                l0 = l1 ; l1 = l2

             end do

          end if

          out(i3) = r(i3)\*norm\*exp(-r(i3)/nn)\*rho\*ll\*l1

       end do

     end subroutine u_exact

   end program fd_hydrogen

*Listing —* ``det/numerov_h.py``

::

   #!/usr/bin/env python3

   """numerov_h.py -- hydrogen radial equation by Numerov shooting (Appendix B).

   u'' = f(r) u ,  f(r) = l(l+1)/r^2 - 2/r - 2E   (atomic units)

   Numerov (local error O(h^6), global O(h^4)):

     u_{i+1} (1 - h^2 f_{i+1}/12) = 2 u_i (1 + 5 h^2 f_i/12) - u_{i-1} (1 - h^2 f_{i-1}/12)

   Outward integration from u_0 = 0, u_1 = h^{l+1}(1 - h/(l+1)), keeping the finite

   limit f(r)u(r) -> -2 (l = 0) at r = 0 in the first step; eigenvalue E_n found by bisection

   on the node count of u on [0, R_max]  (n - l - 1 nodes inside, sign of u(R_max)).

   usage: python3 numerov_h.py 0 60 6000

   """

   import sys


   def shoot(E, l, Rmax, N, start='series'):

       h = Rmax / N

       f = lambda r: l \* (l + 1) / (r \* r) - 2.0 / r - 2.0 \* E

       u0 = 0.0

       u1 = h * (l + 1) * (1.0 - h / (l + 1))     # series start u = r^{l+1}(1 - r/(l+1) + ...)

       g0 = -2.0 if l == 0 else 0.0                  # lim_{r->0} f(r) u(r)  (Coulomb singularity)

       if start == 'naive':                          # pitfall demo: ignore the singular limit

           u1, g0 = h \* (l + 1), 0.0

       f1 = f(h)

       nodes = 0

       for i in range(1, N):

           r2 = (i + 1) \* h

           f2 = f(r2)

           f0 = f(i \* h - h) if i > 1 else 0.0

           if i == 1:

               u2 = (2 \* u1 \* (1 + 5 \* h \* h \* f1 / 12) + h \* h \* g0 / 12) / (1 - h \* h \* f2 / 12)

           else:

               u2 = (2 * u1 * (1 + 5 * h * h * f1 / 12) - u0 * (1 - h * h * f0 / 12)) / (1 - h * h * f2 / 12)

           if u2 \* u1 < 0:

               nodes += 1

           u0, u1, f1 = u1, u2, f2

           if abs(u1) > 1e250:                # rescale to avoid overflow

               u0, u1 = u0 * 1e-250, u1 * 1e-250

       return nodes


   def eigen(n, l, Rmax, N, start='series'):

       lo, hi = -1.0, -1e-6

       target = n - l - 1                     # bound state with n-l-1 interior nodes

       for _ in range(100):

           mid = 0.5 \* (lo + hi)

           if shoot(mid, l, Rmax, N, start) > target:

               hi = mid

           else:

               lo = mid

       return 0.5 \* (lo + hi)


   if __name__ == '__main__':

       l, Rmax, N = int(sys.argv(1)), float(sys.argv(2)), int(sys.argv(3))

       for n in range(l + 1, l + 4):

           E = eigen(n, l, Rmax, N)

           print(f"n={n} l={l}: E_Numerov = {E:.10f}  exact = {-0.5 / n*2:.10f}  err = {E + 0.5 / n*2:.3e}")

*Listing —* ``det/numerov_h.f90``

::

   ! numerov_h.f90 -- hydrogen radial equation by Numerov shooting (Appendix B)

   ! Same algorithm as numerov_h.py (node-count bisection on E).

   ! build: gfortran -O2 numerov_h.f90 -o numerov_h

   ! run  : ./numerov_h 0 60 6000

   program numerov_h

     implicit none

     integer, parameter :: dp = kind(1.0d0)

     character(len=40) :: arg

     real(dp) :: Rmax, lo, hi, mid, E

     integer :: l, N, nq, k

     call get_command_argument(1, arg); read(arg,\*) l

     call get_command_argument(2, arg); read(arg,\*) Rmax

     call get_command_argument(3, arg); read(arg,\*) N

     do nq = l + 1, l + 3

        lo = -1.0_dp ; hi = -1.0e-6_dp

        do k = 1, 100

           mid = 0.5_dp\*(lo + hi)

           if (shoot(mid) > nq - l - 1) then ; hi = mid ; else ; lo = mid ; end if

        end do

        E = 0.5_dp\*(lo + hi)

        write(\*,'(a,i0,a,i0,a,f14.10,a,f14.10,a,es10.3)') 'n=', nq, ' l=', l, &

             ': E_Numerov = ', E, '  exact = ', -0.5_dp/nq*2, '  err = ', E + 0.5_dp/nq*2

     end do

   contains

     real(dp) function f(r, En)

       real(dp), intent(in) :: r, En

       f = l\*(l+1)/(r\*r) - 2.0_dp/r - 2.0_dp\*En

     end function f

     integer function shoot(En)

       real(dp), intent(in) :: En

       real(dp) :: h, u0, u1, u2, f0, f1, f2, g0

       integer :: i

       h = Rmax/N ; u0 = 0.0_dp ; u1 = h*(l+1)*(1.0_dp - h/(l+1))   ! series start

       g0 = 0.0_dp ; if (l == 0) g0 = -2.0_dp      ! lim f\*u at r = 0

       f1 = f(h, En) ; shoot = 0

       do i = 1, N - 1

          f2 = f((i+1)\*h, En)

          if (i == 1) then

             u2 = (2\*u1\*(1 + 5\*h\*h\*f1/12) + h\*h\*g0/12)/(1 - h\*h\*f2/12)

          else

             f0 = f((i-1)\*h, En)

             u2 = (2*u1*(1 + 5*h*h*f1/12) - u0*(1 - h*h*f0/12))/(1 - h*h*f2/12)

          end if

          if (u2\*u1 < 0.0_dp) shoot = shoot + 1

          u0 = u1 ; u1 = u2 ; f1 = f2

          if (abs(u1) > 1.0e250_dp) then ; u0 = u0*1.0e-250_dp ; u1 = u1*1.0e-250_dp ; end if

       end do

     end function shoot

   end program numerov_h

C.3 Recurrences, resonance, iterations and convergence (Chapters 3–6)
---------------------------------------------------------------------

*Listing —* ``rec/rec_demo.py``

::

   #!/usr/bin/env python3

   """rec_demo.py -- recurrence relations in Monte Carlo and deterministic transport (Chapter 3).

   modes

     legendre x t lmax   : forward recurrence (l+1)P_{l+1} = (2l+1) x P_l - l P_{l-1}   (DLMF 18.9.1),

                           verified against the generating function (1-2xt+t^2)^{-1/2} (DLMF 18.12.11)

     expint   x nmax     : E_{n+1}(x) = (e^{-x} - x E_n(x))/n   (DLMF 8.19.12) run FORWARD from E_1

                           and BACKWARD from E_nmax; shows which direction is stable

     skip     k          : LCG skip-ahead  x_{n+k} = g^k x_n mod 2^48 by binary powering,

                           checked against k single steps

     neumann  T c N R    : transmission of a normally incident beam through a slab, split by the

                           number of collisions n: Monte Carlo tally T_n versus the deterministic

                           collision-probability (Neumann-series) recurrence f_{n+1} = c P^T f_n

   usage: python3 rec_demo.py neumann 2.0 0.9 200000 200

   """

   import math

   import sys

   sys.path.insert(0, '/home/claude/lec/code/mc')

   from rng import LCG48, G, M24, M48


   # ------------------------------------------------------------------ Legendre

   def legendre_forward(x, lmax):

       P = [1.0, x]

       for l in range(1, lmax):

           P.append(((2 * l + 1) * x * P(l) - l * P[l - 1]) / (l + 1))

       return P


   # ------------------------------------------------------------------ exponential integrals

   def expint_E1(x):

       """E_1(x): power series for x <= 1, continued fraction (modified Lentz) otherwise."""

       if x <= 1.0:

           s, term, k = 0.0, 1.0, 0

           while True:

               k += 1

               term \*= -x / k

               d = -term / k

               s += d

               if abs(d) < 1e-17 \* abs(s):

                   break

           return -0.5772156649015329 - math.log(x) + s

       b = x + 1.0

       c = 1e300

       d = 1.0 / b

       h = d

       for i in range(1, 500):

           an = -i \* i

           b += 2.0

           d = 1.0 / (an \* d + b)

           c = b + an / c

           de = c \* d

           h \*= de

           if abs(de - 1.0) < 1e-16:

               break

       return h \* math.exp(-x)


   def expint_forward(x, nmax):

       E = [0.0, expint_E1(x)]

       for n in range(1, nmax):

           E.append((math.exp(-x) - x \* E(n)) / n)

       return E          # E(n) = E_n(x), n = 1..nmax


   def expint_backward(x, nmax, start):

       """Backward recurrence E_n = (e^{-x} - n E_{n+1})/x from a given E_nmax."""

       E = [0.0] \* (nmax + 1)

       E(nmax) = start

       for n in range(nmax - 1, 0, -1):

           E(n) = (math.exp(-x) - n \* E[n + 1]) / x

       return E


   # ------------------------------------------------------------------ LCG skip-ahead

   def mulmod48(a, b):

       """(a\*b) mod 2^48 with 24-bit splitting: identical to the Fortran version."""

       a_hi, a_lo = a >> 24, a & 0xFFFFFF

       b_hi, b_lo = b >> 24, b & 0xFFFFFF

       mid = (a_hi * b_lo + a_lo * b_hi) % M24

       return (a_lo * b_lo + mid * M24) % M48


   def skip_ahead(x, k):

       """x_{n+k} = g^k x_n mod 2^48, g^k by square-and-multiply: O(log k) operations."""

       gk, base = 1, G

       while k > 0:

           if k & 1:

               gk = mulmod48(gk, base)

           base = mulmod48(base, base)

           k >>= 1

       return mulmod48(gk, x)


   # ------------------------------------------------------------------ Neumann series

   def E3(x):

       E = expint_forward(x, 3) if x > 0 else None

       return 0.5 if x == 0 else E(3)


   def cp_neumann(T, c, R, nmax):

       """Deterministic: T_n by the collision-probability recurrence (Sigma_t = 1)."""

       h = T / R

       # first-collision density of the uncollided beam in each region

       f = [math.exp(-i * h) - math.exp(-(i + 1) * h) for i in range(R)]

       Pii = 1.0 - (0.5 - E3(h)) / h

       Pij = {}

       for d in range(1, R):

           t = (d - 1) \* h

           Pij(d) = (E3(t) - 2 \* E3(t + h) + E3(t + 2 \* h)) / (2 \* h)

       # probability that a neutron born uniformly/isotropically in region i escapes through x = T

       PR = [(E3((R - 1 - i) \* h) - E3((R - i) \* h)) / (2 \* h) for i in range(R)]

       Tn = [math.exp(-T)]

       for n in range(1, nmax + 1):

           e = [c \* fi for fi in f]                       # emission after the n-th collision

           Tn.append(sum(ei \* PR(i) for i, ei in enumerate(e)))

           f = [e(j) * Pii + sum(e(i) * Pij[abs(i - j)] for i in range(R) if i != j) for j in range(R)]

       return Tn


   def mc_neumann(T, c, N, nmax, seed=13579):

       """Monte Carlo: tally transmission according to the number of collisions suffered."""

       r = LCG48(seed)

       Tn = [0.0] \* (nmax + 1)

       for _ in range(N):

           x, mu, n = 0.0, 1.0, 0

           while True:

               x += -math.log(r.next()) \* mu

               if x >= T:

                   if n <= nmax:

                       Tn(n) += 1.0

                   break

               if x <= 0.0:

                   break

               if r.next() >= c:

                   break

               n += 1

               mu = 2.0 \* r.next() - 1.0

       return [v / N for v in Tn]


   if __name__ == '__main__':

       mode = sys.argv(1)

       if mode == 'legendre':

           x, t, lmax = float(sys.argv(2)), float(sys.argv(3)), int(sys.argv(4))

           P = legendre_forward(x, lmax)

           s = sum(P(l) * t * l for l in range(lmax + 1))

           exact = 1.0 / math.sqrt(1 - 2 \* x \* t + t \* t)

           print(f"x={x} t={t} lmax={lmax}: sum P_l t^l = {s:.15f}  generating fn = {exact:.15f}  "

                 f"diff = {s - exact:.2e}   P_{lmax}({x}) = {P(lmax):.15e}")

       elif mode == 'expint':

           x, nmax = float(sys.argv(2)), int(sys.argv(3))

           Ef = expint_forward(x, nmax)

           Eb = expint_backward(x, nmax, Ef(nmax) \* (1 + 1e-10))     # start perturbed by 1e-10

           print(f"x = {x}:  n   E_n forward            E_n backward (start error 1e-10)   rel. diff")

           for n in (1, 2, 3, 5, 10, 15, 20, 25, 30):

               if n <= nmax:

                   print(f"      {n:3d}  {Ef(n):.15e}  {Eb(n): .15e}  {abs(Eb(n) - Ef(n)) / Ef(n):.2e}")

       elif mode == 'skip':

           k = int(sys.argv(2))

           x0 = 19073486328125

           xs = x0

           for _ in range(k):

               xs = mulmod48(G, xs)

           print(f"k={k}: stepping -> {xs}   skip-ahead -> {skip_ahead(x0, k)}   "

                 f"jump 10^12 -> {skip_ahead(x0, 10\*12)}")

       elif mode == 'neumann':

           T, c, N, R = float(sys.argv(2)), float(sys.argv(3)), int(sys.argv(4)), int(sys.argv(5))

           nmax = 10

           Td = cp_neumann(T, c, R, nmax)

           Tm = mc_neumann(T, c, N, nmax)

           print(f"T={T} c={c}: n   T_n (Monte Carlo)   +/-        T_n (CP recurrence, {R} regions)")

           for n in range(nmax + 1):

               sd = math.sqrt(Tm(n) \* (1 - Tm(n)) / N)

               print(f"           {n:2d}  {Tm(n):.6f}      {sd:.6f}   {Td(n):.6f}")

           print(f"     sum   {sum(Tm):.6f}                 {sum(Td):.6f}")

*Listing —* ``rec/rec_demo.f90``

::

   ! rec_demo.f90 -- recurrence relations in Monte Carlo and deterministic transport (Chapter 3)

   ! Same four modes and algorithms as rec_demo.py (legendre, expint, skip, neumann).

   ! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 rec_demo.f90 -o rec_demo

   ! run  : ./rec_demo neumann 2.0 0.9 200000 200

   program rec_demo

     use rng_mod

     implicit none

     character(len=40) :: mode, arg

     real(dp) :: x, t, s, ex, Tsl, c, sd

     real(dp), allocatable :: P(:), Ef(:), Eb(:), Tm(:), Td(:)

     integer :: lmax, nmax, l, n, i, Nh, R

     integer(i8) :: k, xs, kk

     integer, parameter :: show(9) = (/1, 2, 3, 5, 10, 15, 20, 25, 30/)

     call get_command_argument(1, mode)

     select case (trim(mode))

     case ('legendre')

        call get_command_argument(2, arg); read(arg,\*) x

        call get_command_argument(3, arg); read(arg,\*) t

        call get_command_argument(4, arg); read(arg,\*) lmax

        allocate(P(0:lmax))

        P(0) = 1.0_dp ; P(1) = x

        do l = 1, lmax - 1                          ! DLMF 18.9.1

           P(l+1) = ((2*l + 1)*x*P(l) - l*P(l-1))/(l + 1)

        end do

        s = 0.0_dp

        do l = 0, lmax

           s = s + P(l)*t*l

        end do

        ex = 1.0_dp/sqrt(1.0_dp - 2.0_dp\*x\*t + t\*t)  ! generating function, DLMF 18.12.11

        write(\*,'(a,f4.2,a,f4.2,a,i0,a,f18.15,a,f18.15,a,es9.2,a,i0,a,es22.15)') 'x=', x, ' t=', t, &

             ' lmax=', lmax, ': sum P_l t^l = ', s, '  generating fn = ', ex, '  diff = ', s - ex, &

             '   P_', lmax, ' = ', P(lmax)

     case ('expint')

        call get_command_argument(2, arg); read(arg,\*) x

        call get_command_argument(3, arg); read(arg,\*) nmax

        allocate(Ef(nmax), Eb(nmax))

        call expint_forward(x, nmax, Ef)

        Eb(nmax) = Ef(nmax)\*(1.0_dp + 1.0e-10_dp)   ! start perturbed by 1e-10

        do n = nmax - 1, 1, -1

           Eb(n) = (exp(-x) - n\*Eb(n+1))/x

        end do

        write(\*,'(a,f5.1,a)') 'x = ', x, &

             ':  n   E_n forward            E_n backward (start error 1e-10)   rel. diff'

        do i = 1, 9

           n = show(i)

           if (n <= nmax) write(\*,'(6x,i3,2x,es22.15,2x,es23.15,2x,es9.2)') n, Ef(n), Eb(n), &

                abs(Eb(n) - Ef(n))/Ef(n)

        end do

     case ('skip')

        call get_command_argument(2, arg); read(arg,\*) k

        xs = 19073486328125_i8

        do kk = 1, k

           xs = mulmod48(G, xs)

        end do

        write(\*,'(a,i0,a,i0,a,i0,a,i0)') 'k=', k, ': stepping -> ', xs, '   skip-ahead -> ', &

             skip_ahead(19073486328125_i8, k), '   jump 10^12 -> ', &

             skip_ahead(19073486328125_i8, 1000000000000_i8)

     case ('neumann')

        call get_command_argument(2, arg); read(arg,\*) Tsl

        call get_command_argument(3, arg); read(arg,\*) c

        call get_command_argument(4, arg); read(arg,\*) Nh

        call get_command_argument(5, arg); read(arg,\*) R

        nmax = 10

        allocate(Tm(0:nmax), Td(0:nmax))

        call cp_neumann(Tsl, c, R, nmax, Td)

        call mc_neumann(Tsl, c, Nh, nmax, Tm)

        write(\*,'(a,f4.1,a,f4.2,a,i0,a)') 'T=', Tsl, ' c=', c, &

             ': n   T_n (Monte Carlo)   +/-        T_n (CP recurrence, ', R, ' regions)'

        do n = 0, nmax

           sd = sqrt(Tm(n)\*(1.0_dp - Tm(n))/Nh)

           write(\*,'(11x,i2,2x,f8.6,6x,f8.6,3x,f8.6)') n, Tm(n), sd, Td(n)

        end do

        write(\*,'(a,f8.6,17x,f8.6)') '     sum   ', sum(Tm), sum(Td)

     end select

   contains

     function mulmod48(a, b) result(p)               ! (a\*b) mod 2^48, 24-bit split

       integer(i8), intent(in) :: a, b

       integer(i8) :: p, a_hi, a_lo, b_hi, b_lo, mid

       a_hi = a/M24 ; a_lo = mod(a, M24) ; b_hi = b/M24 ; b_lo = mod(b, M24)

       mid = mod(a_hi*b_lo + a_lo*b_hi, M24)

       p = mod(a_lo*b_lo + mid*M24, M48)

     end function mulmod48

     function skip_ahead(x0, kin) result(xk)         ! g^k by square-and-multiply

       integer(i8), intent(in) :: x0, kin

       integer(i8) :: xk, gk, base, kq

       gk = 1_i8 ; base = G ; kq = kin

       do while (kq > 0)

          if (mod(kq, 2_i8) == 1) gk = mulmod48(gk, base)

          base = mulmod48(base, base)

          kq = kq/2

       end do

       xk = mulmod48(gk, x0)

     end function skip_ahead

     real(dp) function expint_E1(z)                  ! series (z<=1) / continued fraction

       real(dp), intent(in) :: z

       real(dp) :: ssum, term, dd, b, cc, d, h, an, de

       integer :: j

       if (z <= 1.0_dp) then

          ssum = 0.0_dp ; term = 1.0_dp ; j = 0

          do

             j = j + 1

             term = -term\*z/j

             dd = -term/j

             ssum = ssum + dd

             if (abs(dd) < 1.0e-17_dp\*abs(ssum)) exit

          end do

          expint_E1 = -0.5772156649015329_dp - log(z) + ssum

       else

          b = z + 1.0_dp ; cc = 1.0e300_dp ; d = 1.0_dp/b ; h = d

          do j = 1, 499

             an = -real(j\*j, dp)

             b = b + 2.0_dp

             d = 1.0_dp/(an\*d + b)

             cc = b + an/cc

             de = cc\*d

             h = h\*de

             if (abs(de - 1.0_dp) < 1.0e-16_dp) exit

          end do

          expint_E1 = h\*exp(-z)

       end if

     end function expint_E1

     subroutine expint_forward(z, nm, E)             ! DLMF 8.19.12, forward

       real(dp), intent(in) :: z

       integer, intent(in) :: nm

       real(dp), intent(out) :: E(nm)

       integer :: j

       E(1) = expint_E1(z)

       do j = 1, nm - 1

          E(j+1) = (exp(-z) - z\*E(j))/j

       end do

     end subroutine expint_forward

     real(dp) function E3(z)

       real(dp), intent(in) :: z

       real(dp) :: E(3)

       if (z == 0.0_dp) then

          E3 = 0.5_dp

       else

          call expint_forward(z, 3, E) ; E3 = E(3)

       end if

     end function E3

     subroutine cp_neumann(TT, cs, RR, nm, Tn)

       real(dp), intent(in) :: TT, cs

       integer, intent(in) :: RR, nm

       real(dp), intent(out) :: Tn(0:nm)

       real(dp) :: h, f(RR), e(RR), PR(RR), Pd(0:RR-1), tt0

       integer :: ii, jj, nn, dd

       h = TT/RR

       do ii = 1, RR

          f(ii) = exp(-(ii-1)*h) - exp(-ii*h)

          PR(ii) = (E3((RR - ii)\*h) - E3((RR - ii + 1)\*h))/(2.0_dp\*h)

       end do

       Pd(0) = 1.0_dp - (0.5_dp - E3(h))/h

       do dd = 1, RR - 1

          tt0 = (dd - 1)\*h

          Pd(dd) = (E3(tt0) - 2.0_dp\*E3(tt0 + h) + E3(tt0 + 2.0_dp\*h))/(2.0_dp\*h)

       end do

       Tn(0) = exp(-TT)

       do nn = 1, nm

          e = cs\*f

          Tn(nn) = sum(e\*PR)

          do jj = 1, RR

             f(jj) = 0.0_dp

             do ii = 1, RR

                f(jj) = f(jj) + e(ii)\*Pd(abs(ii - jj))

             end do

          end do

       end do

     end subroutine cp_neumann

     subroutine mc_neumann(TT, cs, NN, nm, Tn)

       real(dp), intent(in) :: TT, cs

       integer, intent(in) :: NN, nm

       real(dp), intent(out) :: Tn(0:nm)

       real(dp) :: xx, mu

       integer :: hh, nc

       call rng_seed(13579_i8)

       Tn = 0.0_dp

       do hh = 1, NN

          xx = 0.0_dp ; mu = 1.0_dp ; nc = 0

          do

             xx = xx - log(rng())\*mu

             if (xx >= TT) then

                if (nc <= nm) Tn(nc) = Tn(nc) + 1.0_dp

                exit

             end if

             if (xx <= 0.0_dp) exit

             if (rng() >= cs) exit

             nc = nc + 1

             mu = 2.0_dp\*rng() - 1.0_dp

          end do

       end do

       Tn = Tn/NN

     end subroutine mc_neumann

   end program rec_demo

*Listing —* ``res/resonance.py``

::

   #!/usr/bin/env python3

   """resonance.py -- resonance absorption in an infinite homogeneous H + U-238 mixture (Chapter 4).

   One single-level Breit-Wigner (SLBW) capture resonance of U-238 at E0 = 6.674 eV, Doppler

   broadened with the psi function (Duderstadt & Hamilton 1976, Ch. 8 Sec. II):

       sigma_g(E)   = sigma0 (Gamma_g/Gamma) sqrt(E0/E) psi(x, xi)

       sigma_n,r(E) = sigma0 (Gamma_n/Gamma) psi(x, xi)           (interference term neglected)

       psi(x, xi)   = xi/(2 sqrt(pi)) Int exp(-xi^2 (x-y)^2/4) / (1+y^2) dy,

       x = 2(E-E0)/Gamma,  xi = Gamma/Delta,  Delta = sqrt(4 E0 kT / A).

   Moderator: hydrogen (alpha = 0), dilution sigma_d = N_H sigma_H / N_U barns per U atom.

   Source: 1 neutron at E_s = 50 eV; "escaped" = slowed below E_c = 4 eV.

   Three ways to obtain the resonance escape probability p:

     mc   : analog Monte Carlo slowing down (collision by collision)

     det  : deterministic solution of the slowing-down integral equation on a fine energy grid,

            marched downwards in energy (a recurrence: each F_i uses only higher energies)

     nr/wr: narrow-resonance and wide-resonance (infinite-mass) approximations

   usage: python3 resonance.py 100 300 200000      (sigma_d (b), T (K), MC histories)

   """

   import math

   import sys

   import numpy as np

   sys.path.insert(0, '/home/claude/lec/code/mc')

   from rng import LCG48

   # ---- resonance data (U-238, 6.67 eV)  [VERIFY against an evaluated file, e.g. ENDF/B-VIII.0]

   E0, GN, GG, A, SIGP = 6.674, 1.476e-3, 23.0e-3, 238.0508, 10.6

   GAM = GN + GG

   SIG0 = 2.6056e6 \* ((A + 1) / A) \* 2 \* (GN / GAM) / E0       # peak total resonance xs, barns

   KB = 8.617333e-5

   ES, EC, NE = 50.0, 4.0, 25001

   ALPHA = ((A - 1) / (A + 1)) \* 2


   def psi(x, xi):

       """Doppler-broadened line shape; xi = inf (T = 0) -> Lorentzian."""

       if xi is None:

           return 1.0 / (1.0 + x \* x)

       if abs(x) > 200.0:

           return 1.0 / (1.0 + x \* x)

       W = 12.0 / xi

       y = np.linspace(x - W, x + W, 4001)

       f = np.exp(-xi * xi * (x - y) * 2 / 4.0) / (1.0 + y * y)

       return xi / (2.0 * math.sqrt(math.pi)) * float(np.sum((f[1:] + f[:-1]) * 0.5) * (y(1) - y(0)))


   def xs_table(T):

       """Cross-section table on a logarithmic energy grid E_i = ES exp(-i du), i = 0..NE-1."""

       du = math.log(ES / EC) / (NE - 1)

       E = ES * np.exp(-du * np.arange(NE))

       xi = None if T == 0 else GAM / math.sqrt(4.0 \* E0 \* KB \* T / A)

       ps = np.array([psi(2.0 \* (e - E0) / GAM, xi) for e in E])

       sg = SIG0 \* (GG / GAM) \* np.sqrt(E0 / E) \* ps

       sn = SIG0 * (GN / GAM) * ps

       return E, du, sg, sn


   def interp(tab, E, du):

       t = math.log(ES / E) / du

       i = min(int(t), NE - 2)

       f = t - i

       return tab(i) + f \* (tab[i + 1] - tab(i))


   def p_mc(sd, T, N, seed=97531, tab=None):

       E_, du, sg, sn = tab if tab is not None else xs_table(T)

       sgl, snl = sg.tolist(), sn.tolist()

       r = LCG48(seed)

       esc = 0

       for _ in range(N):

           E = ES

           while True:

               g = interp(sgl, E, du)

               su = SIGP + interp(snl, E, du)

               st = g + su + sd

               xi1 = r.next()

               if xi1 < g / st:

                   break                                   # captured in the resonance

               if xi1 < (g + su) / st:

                   E *= ALPHA + (1.0 - ALPHA) * r.next()   # elastic scatter on U-238

               else:

                   E \*= r.next()                           # elastic scatter on hydrogen

               if E < EC:

                   esc += 1

                   break

       p = esc / N

       return p, math.sqrt(p \* (1 - p) / N)


   def p_det(sd, T, tab=None):

       """March F(E) (collision density per unit energy) down the grid with the trapezoid rule."""

       E, du, sg, sn = tab if tab is not None else xs_table(T)

       su = SIGP + sn

       st = sg + su + sd

       cH, cU, cg = sd / st, su / st, sg / st

       gH = np.zeros(NE); gU = np.zeros(NE); F = np.zeros(NE)

       CH = np.zeros(NE); CU = np.zeros(NE)              # cumulative integrals from ES downward

       shift = math.log(1.0 / ALPHA) / du                # index offset of E/alpha

       A_abs = cg(0)                                     # first collision at ES captured

       for i in range(1, NE):

           w = E[i - 1] - E(i)

           # source: first collisions at ES scatter into [0, ES) (H) or [alpha ES, ES) (U)

           S1 = cH(0) / ES + (cU(0) / ((1 - ALPHA) * ES) if E(i) >= ALPHA * ES else 0.0)

           accH = CH[i - 1] + 0.5 * w * gH[i - 1]

           top = i - shift                                # fractional index of E_i/alpha

           if top <= 0:

               CUtop = 0.0

           else:

               j = int(top); f = top - j

               CUtop = CU(j) + f \* (CU[j + 1] - CU(j)) if j + 1 < i else CU(j)

           accU = CU[i - 1] + 0.5 * w * gU[i - 1] - CUtop

           denom = 1.0 - 0.5 * w * (cH(i) + cU(i) / (1 - ALPHA)) / E(i)

           F(i) = (S1 + accH + accU / (1 - ALPHA)) / denom

           gH(i) = cH(i) \* F(i) / E(i)

           gU(i) = cU(i) \* F(i) / E(i)

           CH(i) = CH[i - 1] + 0.5 * w * (gH[i - 1] + gH(i))

           CU(i) = CU[i - 1] + 0.5 * w * (gU[i - 1] + gU(i))

       a = cg \* F

       A_abs += float(np.sum(0.5 * (a[1:] + a[:-1]) * (E[:-1] - E[1:])))

       return 1.0 - A_abs, E, F


   def p_nr_wr(sd, T, tab=None):

       E, du, sg, sn = tab if tab is not None else xs_table(T)

       sb = sd + SIGP

       xiU = 1.0 + ALPHA \* math.log(ALPHA) / (1.0 - ALPHA)

       fnr = sg \* sb / (sg + sn + sb)

       fwr = sg \* sd / (sg + sd)

       I_nr = float(np.sum(0.5 * (fnr[1:] + fnr[:-1])) * du)      # Int ... dE/E = Int ... du

       I_wr = float(np.sum(0.5 * (fwr[1:] + fwr[:-1])) * du)

       return math.exp(-I_nr / (sd + xiU \* SIGP)), math.exp(-I_wr / sd), I_nr, I_wr


   if __name__ == '__main__':

       sd, T, N = float(sys.argv(1)), float(sys.argv(2)), int(sys.argv(3))

       tab = xs_table(T)

       pm, sm = p_mc(sd, T, N, tab=tab)

       pd, _, _ = p_det(sd, T, tab=tab)

       pnr, pwr, Inr, Iwr = p_nr_wr(sd, T, tab=tab)

       print(f"sigma_d={sd:g} b T={T:g} K  sigma0={SIG0:.0f} b: p_MC = {pm:.5f} +/- {sm:.5f}   "

             f"p_det = {pd:.5f}   p_NR = {pnr:.5f}   p_WR = {pwr:.5f}   I_NR = {Inr:.3f} b")

*Listing —* ``res/resonance.f90``

::

   ! resonance.f90 -- resonance absorption in an infinite H + U-238 mixture (Chapter 4)

   ! Same model and algorithms as resonance.py: SLBW resonance at 6.674 eV with psi-function

   ! Doppler broadening; Monte Carlo slowing down; deterministic marching solution of the

   ! slowing-down equation; NR and WR approximations.

   ! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 resonance.f90 -o resonance

   ! run  : ./resonance 100 300 200000      (sigma_d (b), T (K), MC histories)

   program resonance

     use rng_mod

     implicit none

     real(dp), parameter :: E0 = 6.674_dp, GN = 1.476e-3_dp, GG = 23.0e-3_dp, A = 238.0508_dp

     real(dp), parameter :: SIGP = 10.6_dp, KB = 8.617333e-5_dp, ES = 50.0_dp, EC = 4.0_dp

     real(dp), parameter :: PI = 3.141592653589793_dp

     integer, parameter :: NE = 25001

     real(dp) :: GAM, SIG0, ALPHA, du, sd, T, xi, pm, sm, pdet, pnr, pwr, Inr, Iwr

     real(dp) :: E(NE), sg(NE), sn(NE)

     character(len=40) :: arg

     integer :: N, i

     call get_command_argument(1, arg); read(arg,\*) sd

     call get_command_argument(2, arg); read(arg,\*) T

     call get_command_argument(3, arg); read(arg,\*) N

     GAM = GN + GG

     SIG0 = 2.6056e6_dp\*((A + 1)/A)\*2\*(GN/GAM)/E0

     ALPHA = ((A - 1)/(A + 1))\*2

     du = log(ES/EC)/(NE - 1)

     xi = -1.0_dp

     if (T > 0.0_dp) xi = GAM/sqrt(4.0_dp\*E0\*KB\*T/A)

     do i = 1, NE                                   ! cross-section table

        E(i) = ES*exp(-du*(i - 1))

        sg(i) = SIG0*(GG/GAM)*sqrt(E0/E(i))*psi(2.0_dp*(E(i) - E0)/GAM, xi)

        sn(i) = SIG0\*(GN/GAM)\*psi(2.0_dp\*(E(i) - E0)/GAM, xi)

     end do

     call p_mc(pm, sm)

     call p_det(pdet)

     call p_nr_wr(pnr, pwr, Inr, Iwr)

     write(\*,'(a,f6.0,a,f6.0,a,f7.0,a,f8.5,a,f8.5,a,f8.5,a,f8.5,a,f8.5,a,f7.3,a)') 'sigma_d=', sd, &

          ' b T=', T, ' K  sigma0=', SIG0, ' b: p_MC = ', pm, ' +/- ', sm, '   p_det = ', pdet, &

          '   p_NR = ', pnr, '   p_WR = ', pwr, '   I_NR = ', Inr, ' b'

   contains

     real(dp) function psi(x, xq)                   ! Doppler line shape (trapezoid, 4001 points)

       real(dp), intent(in) :: x, xq

       real(dp) :: W, y, dy, f, s

       integer :: k

       if (xq < 0.0_dp .or. abs(x) > 200.0_dp) then

          psi = 1.0_dp/(1.0_dp + x\*x) ; return

       end if

       W = 12.0_dp/xq ; dy = 2.0_dp\*W/4000.0_dp ; s = 0.0_dp

       do k = 0, 4000

          y = x - W + k\*dy

          f = exp(-xq*xq*(x - y)*2/4.0_dp)/(1.0_dp + y*y)

          if (k == 0 .or. k == 4000) f = 0.5_dp\*f

          s = s + f

       end do

       psi = xq/(2.0_dp\*sqrt(PI))\*s\*dy

     end function psi

     real(dp) function interp(tab, En)

       real(dp), intent(in) :: tab(NE), En

       real(dp) :: tq, f

       integer :: j

       tq = log(ES/En)/du ; j = min(int(tq), NE - 2) ; f = tq - j

       interp = tab(j+1) + f\*(tab(j+2) - tab(j+1))

     end function interp

     subroutine p_mc(p, s)

       real(dp), intent(out) :: p, s

       real(dp) :: En, g, su, st, x1

       integer :: h, esc

       call rng_seed(97531_i8)

       esc = 0

       do h = 1, N

          En = ES

          do

             g = interp(sg, En) ; su = SIGP + interp(sn, En) ; st = g + su + sd

             x1 = rng()

             if (x1 < g/st) exit                          ! captured

             if (x1 < (g + su)/st) then

                En = En*(ALPHA + (1.0_dp - ALPHA)*rng())  ! U-238 elastic

             else

                En = En\*rng()                             ! hydrogen elastic

             end if

             if (En < EC) then ; esc = esc + 1 ; exit ; end if

          end do

       end do

       p = real(esc, dp)/N ; s = sqrt(p\*(1.0_dp - p)/N)

     end subroutine p_mc

     subroutine p_det(p)

       real(dp), intent(out) :: p

       real(dp) :: su(NE), st(NE), cH(NE), cU(NE), cg(NE), gH(NE), gU(NE), F(NE), CHc(NE), CUc(NE)

       real(dp) :: w, S1, accH, accU, top, ff, CUtop, denom, Aabs, shift, a1, a2

       integer :: j, jj

       su = SIGP + sn ; st = sg + su + sd

       cH = sd/st ; cU = su/st ; cg = sg/st

       gH = 0 ; gU = 0 ; F = 0 ; CHc = 0 ; CUc = 0

       shift = log(1.0_dp/ALPHA)/du

       Aabs = cg(1)

       do j = 2, NE                                   ! march downwards in energy

          w = E(j-1) - E(j)

          S1 = cH(1)/ES

          if (E(j) >= ALPHA*ES) S1 = S1 + cU(1)/((1.0_dp - ALPHA)*ES)

          accH = CHc(j-1) + 0.5_dp*w*gH(j-1)

          top = (j - 1) - shift                       ! 0-based fractional index of E_j/alpha

          if (top <= 0.0_dp) then

             CUtop = 0.0_dp

          else

             jj = int(top) ; ff = top - jj

             if (jj + 1 < j - 1) then

                CUtop = CUc(jj+1) + ff\*(CUc(jj+2) - CUc(jj+1))

             else

                CUtop = CUc(jj+1)

             end if

          end if

          accU = CUc(j-1) + 0.5_dp*w*gU(j-1) - CUtop

          denom = 1.0_dp - 0.5_dp*w*(cH(j) + cU(j)/(1.0_dp - ALPHA))/E(j)

          F(j) = (S1 + accH + accU/(1.0_dp - ALPHA))/denom

          gH(j) = cH(j)*F(j)/E(j) ; gU(j) = cU(j)*F(j)/E(j)

          CHc(j) = CHc(j-1) + 0.5_dp*w*(gH(j-1) + gH(j))

          CUc(j) = CUc(j-1) + 0.5_dp*w*(gU(j-1) + gU(j))

       end do

       do j = 2, NE

          a1 = cg(j-1)*F(j-1) ; a2 = cg(j)*F(j)

          Aabs = Aabs + 0.5_dp*(a1 + a2)*(E(j-1) - E(j))

       end do

       p = 1.0_dp - Aabs

     end subroutine p_det

     subroutine p_nr_wr(pn, pw, In, Iw)

       real(dp), intent(out) :: pn, pw, In, Iw

       real(dp) :: sb, xiU, fn(NE), fw(NE)

       sb = sd + SIGP

       xiU = 1.0_dp + ALPHA\*log(ALPHA)/(1.0_dp - ALPHA)

       fn = sg\*sb/(sg + sn + sb)

       fw = sg\*sd/(sg + sd)

       In = sum(0.5_dp*(fn(2:) + fn(:NE-1)))*du

       Iw = sum(0.5_dp*(fw(2:) + fw(:NE-1)))*du

       pn = exp(-In/(sd + xiU\*SIGP)) ; pw = exp(-Iw/sd)

     end subroutine p_nr_wr

   end program resonance

*Listing —* ``iter/iter_demo.py``

::

   #!/usr/bin/env python3

   """iter_demo.py -- iterative and recursive algorithms in both families (Chapter 5).

   modes

     wielandt a ke_off      : one-group diffusion k-eigenvalue of a thick Ua slab (half-thickness a,

                              400 cells): plain power iteration versus Wielandt-shifted iteration

                                 (A - F/k_e) phi^{n+1} = (1/k^n - 1/k_e) F phi^n ,  k_e = k^n + ke_off

     gmres L c N nx m       : S_N fixed-source slab (Sigma_t = 1, vacuum faces, uniform source):

                              source iteration versus restarted GMRES(m) on (I - K) phi = b,

                              K = transport sweep of the scattering source; counts sweeps

     autocorr alpha delta n : Metropolis chain of the hydrogen VMC (Chapter 1): normalised

                              autocorrelation, integrated autocorrelation time tau_int (Sokal window),

                              effective sample size and error

   usage: python3 iter_demo.py gmres 100 0.999 8 1000 20

   """

   import math

   import sys

   sys.path.insert(0, '/home/claude/lec/code/det')

   sys.path.insert(0, '/home/claude/lec/code/mc')

   import diff1d

   import sn_slab

   from rng import LCG48


   # ------------------------------------------------------------------ Wielandt shift

   def thomas(a, b, c, d):

       return sn_slab.thomas(a, b, c, d)


   def wielandt(a, ke_off, nx=400, tol=1e-10):

       diff1d.set_material('Ua')

       A_, B_, C_, vol, h = diff1d.build('slab', a, nx)

       nuSf = diff1d.NU \* diff1d.SIG_F

       res = {}

       for mode in ('power', 'wielandt'):

           phi, k, it = [1.0] \* nx, 1.0, 0

           hist = []

           while True:

               it += 1

               Fphi = [nuSf * phi(i) * vol(i) for i in range(nx)]

               if mode == 'power':

                   psi = thomas(A_, B_, C_, [f / k for f in Fphi])

                   kn = k \* sum(nuSf \* psi(i) \* vol(i) for i in range(nx)) / sum(Fphi)

                   s = sum(psi)

                   phin = [v / s \* nx for v in psi]

               else:

                   ke = k + ke_off

                   Bs = [B_(i) - nuSf \* vol(i) / ke for i in range(nx)]     # A - F/k_e

                   psi = thomas(A_, Bs, C_, Fphi)

                   mu = sum(Fphi) / sum(nuSf * psi(i) * vol(i) for i in range(nx))   # = 1/k - 1/k_e

                   kn = 1.0 / (mu + 1.0 / ke)

                   s = sum(psi)

                   phin = [v / s \* nx for v in psi]

               hist.append(abs(kn - k))

               dk = abs(kn - k)

               k, phi = kn, phin

               if dk < tol and it > 2:

                   break

           res(mode) = (k, it, hist)

       return res


   # ------------------------------------------------------------------ GMRES on the sweep operator

   def make_ops(L, c, N, nx):

       mu, w = sn_slab.gauss_legendre(N)

       dx = L / nx

       def sweep_iso(src):                       # phi = L^{-1} (src/2), vacuum faces

           q = [0.5 \* s for s in src]

           phi, \*_ = sn_slab.sweep(nx, dx, 1.0, q, mu, w, 'vacuum')

           return phi

       b = sweep_iso([1.0] \* nx)

       K = lambda v: sweep_iso([c \* x for x in v])

       return K, b


   def si_solve(K, b, tol=1e-8, maxit=200000):

       x = [0.0] \* len(b)

       for it in range(1, maxit + 1):

           xn = [bi + ki for bi, ki in zip(b, K(x))]

           err = max(abs(p - q) for p, q in zip(xn, x))

           x = xn

           if err < tol \* max(abs(v) for v in x):

               return x, it

       return x, maxit


   def gmres_solve(K, b, m=20, tol=1e-8, maxrestart=500):

       """Restarted GMRES(m) for (I - K) x = b with modified Gram-Schmidt and Givens rotations."""

       n = len(b)

       dot = lambda u, v: sum(p \* q for p, q in zip(u, v))

       Aop = lambda v: [vi - ki for vi, ki in zip(v, K(v))]

       x = [0.0] \* n

       bnorm = math.sqrt(dot(b, b))

       sweeps = 0

       for _ in range(maxrestart):

           r = [bi - ai for bi, ai in zip(b, Aop(x))]; sweeps += 1

           beta = math.sqrt(dot(r, r))

           if beta < tol \* bnorm:

               return x, sweeps

           V = [[ri / beta for ri in r]]

           H = [[0.0] \* m for _ in range(m + 1)]

           cs, sn, g = [0.0] \* m, [0.0] \* m, (beta) + [0.0] \* m

           j_end = m

           for j in range(m):

               wv = Aop(V(j)); sweeps += 1

               for i in range(j + 1):

                   H(i)(j) = dot(wv, V(i))

                   wv = [a - H(i)(j) \* vv for a, vv in zip(wv, V(i))]

               H[j + 1](j) = math.sqrt(dot(wv, wv))

               V.append([a / H[j + 1](j) for a in wv] if H[j + 1](j) > 0 else wv)

               for i in range(j):                                    # apply old rotations

                   t = cs(i) * H(i)(j) + sn(i) * H[i + 1](j)

                   H[i + 1](j) = -sn(i) * H(i)(j) + cs(i) * H[i + 1](j)

                   H(i)(j) = t

               den = math.hypot(H(j)(j), H[j + 1](j))

               cs(j), sn(j) = H(j)(j) / den, H[j + 1](j) / den

               H(j)(j) = den; H[j + 1](j) = 0.0

               g[j + 1] = -sn(j) * g(j); g(j) = cs(j) * g(j)

               if abs(g[j + 1]) < tol \* bnorm:

                   j_end = j + 1

                   break

           y = [0.0] \* j_end

           for i in range(j_end - 1, -1, -1):

               y(i) = (g(i) - sum(H(i)(k) \* y(k) for k in range(i + 1, j_end))) / H(i)(i)

           for i in range(j_end):

               x = [xi + y(i) \* vi for xi, vi in zip(x, V(i))]

       return x, sweeps


   # ------------------------------------------------------------------ Markov-chain autocorrelation

   def autocorr(alpha, delta, n, seed=24680):

       r = LCG48(seed)

       x, y, z = 0.5, 0.5, 0.5

       rr = math.sqrt(x \* x + y \* y + z \* z)

       s, acc = [], 0

       for step in range(n + 10000):

           xn, yn, zn = x + delta \* (r.next() - 0.5), y + delta \* (r.next() - 0.5), z + delta \* (r.next() - 0.5)

           rn = math.sqrt(xn \* xn + yn \* yn + zn \* zn)

           if r.next() < math.exp(-2.0 * alpha * (rn - rr)):

               x, y, z, rr = xn, yn, zn, rn

               acc += step >= 10000

           if step >= 10000:

               s.append(-0.5 * alpha * alpha + (alpha - 1.0) / rr)

       m = sum(s) / n

       d = [v - m for v in s]

       c0 = sum(v \* v for v in d) / n

       tau, t, rho = 0.5, 1, []

       while True:                                   # Sokal's automatic window: stop at t >= 6 tau

           ct = sum(d(i) \* d[i + t] for i in range(n - t)) / (n - t)

           rho.append(ct / c0)

           tau += ct / c0

           if t >= 6 \* tau or t > n // 10:

               break

           t += 1

       neff = n / (2 \* tau)

       return m, math.sqrt(c0 / n), math.sqrt(c0 / neff), tau, acc / n, rho


   if __name__ == '__main__':

       mode = sys.argv(1)

       if mode == 'wielandt':

           a, off = float(sys.argv(2)), float(sys.argv(3))

           res = wielandt(a, off)

           for k_, v in res.items():

               print(f"{k_:9s}: k = {v(0):.10f}   iterations = {v(1)}")

       elif mode == 'gmres':

           L, c, N, nx, m = float(sys.argv(2)), float(sys.argv(3)), int(sys.argv(4)), int(sys.argv(5)), int(sys.argv(6))

           K, b = make_ops(L, c, N, nx)

           xs, its = si_solve(K, b)

           xg, sw = gmres_solve(K, b, m)

           print(f"L={L} c={c} S{N} cells={nx}: SI sweeps = {its}   phi(mid) = {xs[nx // 2]:.6f}

|   "

                 f"GMRES({m}) sweeps = {sw}   phi(mid) = {xg[nx // 2]:.6f}")

       elif mode == 'autocorr':

           alpha, delta, n = float(sys.argv(2)), float(sys.argv(3)), int(sys.argv(4))

           m, naive, err, tau, acc, _ = autocorr(alpha, delta, n)

           print(f"alpha={alpha} delta={delta} n={n}: E = {m:.6f}  naive err = {naive:.6f}  "

                 f"tau_int = {tau:.2f}  N_eff = {n / (2 \* tau):.0f}  err = {err:.6f}  acceptance = {acc:.3f}")

*Listing —* ``iter/iter_demo.f90``

::

   ! iter_demo.f90 -- iterative and recursive algorithms (Chapter 5); same modes as iter_demo.py

   !   wielandt a ke_off       power iteration vs Wielandt shift, Ua slab diffusion (400 cells)

   !   gmres L c N nx m        S_N fixed source: source iteration vs restarted GMRES(m)

   !   autocorr alpha delta n  Metropolis chain: integrated autocorrelation time (Sokal window)

   ! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 iter_demo.f90 -o iter_demo

   program iter_demo

     use rng_mod

     implicit none

     real(dp), parameter :: PI = 3.141592653589793_dp

     character(len=40) :: mode, arg

     integer :: nq, nx, m, n

     real(dp) :: a, off, L, c, alpha, delta

     real(dp), allocatable :: mu(:), w(:)

     call get_command_argument(1, mode)

     select case (trim(mode))

     case ('wielandt')

        call get_command_argument(2, arg); read(arg,\*) a

        call get_command_argument(3, arg); read(arg,\*) off

        call run_wielandt(a, off, 400)

     case ('gmres')

        call get_command_argument(2, arg); read(arg,\*) L

        call get_command_argument(3, arg); read(arg,\*) c

        call get_command_argument(4, arg); read(arg,\*) nq

        call get_command_argument(5, arg); read(arg,\*) nx

        call get_command_argument(6, arg); read(arg,\*) m

        allocate(mu(nq), w(nq))

        call gauss_legendre(nq, mu, w)

        call run_gmres()

     case ('autocorr')

        call get_command_argument(2, arg); read(arg,\*) alpha

        call get_command_argument(3, arg); read(arg,\*) delta

        call get_command_argument(4, arg); read(arg,\*) n

        call run_autocorr()

     end select

   contains

     ! ======================================================== Wielandt

     subroutine run_wielandt(ah, ke_off, nc)

       real(dp), intent(in) :: ah, ke_off

       integer, intent(in) :: nc

       real(dp), parameter :: ST = 0.32640_dp, SF = 0.065280_dp, SCp = 0.013056_dp, NUv = 2.70_dp

       real(dp) :: D, SA, h, g, t, av(nc), bv(nc), cv(nc), bs(nc), vol(nc), area(0:nc)

       real(dp) :: phi(nc), psi(nc), Fphi(nc), k, kn, ke, muw, s

       integer :: i, it, imode

       D = 1.0_dp/(3.0_dp\*ST) ; SA = SF + SCp ; h = ah/nc

       area = 1.0_dp

       vol = h

       av = 0 ; bv = 0 ; cv = 0

       do i = 1, nc

          bv(i) = SA\*vol(i)

          if (i > 1)  then ; t = D\*area(i-1)/h ; av(i) = -t ; bv(i) = bv(i) + t ; end if

          if (i < nc) then ; t = D\*area(i)/h   ; cv(i) = -t ; bv(i) = bv(i) + t ; end if

       end do

       g = (2.0_dp\*D/h)\*0.5_dp/(0.5_dp + 2.0_dp\*D/h)

       bv(nc) = bv(nc) + g\*area(nc)

       do imode = 1, 2

          phi = 1.0_dp ; k = 1.0_dp ; it = 0

          do

             it = it + 1

             Fphi = NUv\*SF\*phi\*vol

             if (imode == 1) then

                call thomas(nc, av, bv, cv, Fphi/k, psi)

                kn = k*sum(NUv*SF*psi*vol)/sum(Fphi)

             else

                ke = k + ke_off

                bs = bv - NUv*SF*vol/ke                ! A - F/k_e

                call thomas(nc, av, bs, cv, Fphi, psi)

                muw = sum(Fphi)/sum(NUv\*SF\*psi\*vol)     ! = 1/k - 1/k_e

                kn = 1.0_dp/(muw + 1.0_dp/ke)

             end if

             s = sum(psi) ; phi = psi/s\*nc

             if (abs(kn - k) < 1.0e-10_dp .and. it > 2) then ; k = kn ; exit ; end if

             k = kn

          end do

          if (imode == 1) then

             write(\*,'(a,f14.10,a,i0)') 'power    : k = ', k, '   iterations = ', it

          else

             write(\*,'(a,f14.10,a,i0)') 'wielandt : k = ', k, '   iterations = ', it

          end if

       end do

     end subroutine run_wielandt

     ! ======================================================== S_N operators and GMRES

     subroutine gauss_legendre(nn, x, wt)

       integer, intent(in) :: nn

       real(dp), intent(out) :: x(nn), wt(nn)

       real(dp) :: z, p0, p1, p2, dpn, dz, tm

       integer :: i, j, k2, it

       do i = 1, nn

          z = cos(PI\*(i - 1 + 0.75_dp)/(nn + 0.5_dp))

          do it = 1, 100

             p0 = 1.0_dp ; p1 = z

             do k2 = 2, nn

                p2 = ((2*k2 - 1)*z*p1 - (k2 - 1)*p0)/k2 ; p0 = p1 ; p1 = p2

             end do

             dpn = nn\*(z\*p1 - p0)/(z\*z - 1.0_dp) ; dz = p1/dpn ; z = z - dz

             if (abs(dz) < 1.0e-15_dp) exit

          end do

          x(i) = z ; wt(i) = 2.0_dp/((1.0_dp - z\*z)\*dpn\*dpn)

       end do

       do i = 1, nn - 1

          do j = i + 1, nn

             if (x(j) < x(i)) then

                tm = x(i); x(i) = x(j); x(j) = tm ; tm = wt(i); wt(i) = wt(j); wt(j) = tm

             end if

          end do

       end do

     end subroutine gauss_legendre

     subroutine sweep_iso(src, phi)               ! phi = L^{-1}(src/2), vacuum faces, Sigma_t = 1

       real(dp), intent(in) :: src(:)

       real(dp), intent(out) :: phi(:)

       real(dp) :: dx, am, c2, pin, pc

       integer :: k2, i

       dx = L/nx ; phi = 0.0_dp

       do k2 = 1, nq

          am = abs(mu(k2)) ; c2 = 2.0_dp\*am/dx ; pin = 0.0_dp

          if (mu(k2) < 0.0_dp) then

             do i = nx, 1, -1

                pc = (0.5_dp*src(i) + c2*pin)/(1.0_dp + c2)

                phi(i) = phi(i) + w(k2)*pc ; pin = 2.0_dp*pc - pin

             end do

          else

             do i = 1, nx

                pc = (0.5_dp*src(i) + c2*pin)/(1.0_dp + c2)

                phi(i) = phi(i) + w(k2)*pc ; pin = 2.0_dp*pc - pin

             end do

          end if

       end do

     end subroutine sweep_iso

     subroutine applyA(v, out)                    ! (I - K) v,  K v = sweep(c v)

       real(dp), intent(in) :: v(:)

       real(dp), intent(out) :: out(:)

       call sweep_iso(c\*v, out)

       out = v - out

     end subroutine applyA

     subroutine run_gmres()

       real(dp) :: b(nx), xs(nx), xn(nx), kx(nx), xg(nx), r(nx), wv(nx)

       real(dp) :: V(nx, m+1), H(m+1, m), cs(m), sn(m), gv(m+1), y(m)

       real(dp) :: err, beta, bnorm, den, tq

       integer :: its, sweeps, i, j, jend, kk, restart

       call sweep_iso((/(1.0_dp, i = 1, nx)/), b)

       xs = 0.0_dp                                 ! ---- source iteration

       do its = 1, 200000

          call sweep_iso(c\*xs, kx) ; xn = b + kx

          err = maxval(abs(xn - xs)) ; xs = xn

          if (err < 1.0e-8_dp\*maxval(abs(xs))) exit

       end do

       xg = 0.0_dp ; sweeps = 0 ; bnorm = sqrt(sum(b\*b))   ! ---- GMRES(m)

       do restart = 1, 500

          call applyA(xg, r) ; r = b - r ; sweeps = sweeps + 1

          beta = sqrt(sum(r\*r))

          if (beta < 1.0e-8_dp\*bnorm) exit

          V = 0 ; H = 0 ; gv = 0 ; gv(1) = beta ; V(:,1) = r/beta ; jend = m

          do j = 1, m

             call applyA(V(:,j), wv) ; sweeps = sweeps + 1

             do i = 1, j                           ! modified Gram-Schmidt

                H(i,j) = sum(wv*V(:,i)) ; wv = wv - H(i,j)*V(:,i)

             end do

             H(j+1,j) = sqrt(sum(wv\*wv))

             if (H(j+1,j) > 0.0_dp) V(:,j+1) = wv/H(j+1,j)

             do i = 1, j - 1                       ! apply previous Givens rotations

                tq = cs(i)*H(i,j) + sn(i)*H(i+1,j)

                H(i+1,j) = -sn(i)*H(i,j) + cs(i)*H(i+1,j)

                H(i,j) = tq

             end do

             den = hypot(H(j,j), H(j+1,j))

             cs(j) = H(j,j)/den ; sn(j) = H(j+1,j)/den

             H(j,j) = den ; H(j+1,j) = 0.0_dp

             gv(j+1) = -sn(j)*gv(j) ; gv(j) = cs(j)*gv(j)

             if (abs(gv(j+1)) < 1.0e-8_dp\*bnorm) then ; jend = j ; exit ; end if

          end do

          do i = jend, 1, -1                       ! back substitution

             y(i) = gv(i)

             do kk = i + 1, jend

                y(i) = y(i) - H(i,kk)\*y(kk)

             end do

             y(i) = y(i)/H(i,i)

          end do

          do i = 1, jend

             xg = xg + y(i)\*V(:,i)

          end do

       end do

       write(\*,'(a,f6.1,a,f6.4,a,i0,a,i0,a,i0,a,f12.6,a,i0,a,i0,a,f12.6)') 'L=', L, ' c=', c, ' S', nq, &

            ' cells=', nx, ': SI sweeps = ', its, '   phi(mid) = ', xs(nx/2+1), '

|   GMRES(', m, &

            ') sweeps = ', sweeps, '   phi(mid) = ', xg(nx/2+1)

     end subroutine run_gmres

     subroutine thomas(nn, aa, bb, cc, dd, x)

       integer, intent(in) :: nn

       real(dp), intent(in) :: aa(nn), bb(nn), cc(nn), dd(nn)

       real(dp), intent(out) :: x(nn)

       real(dp) :: cp(nn), dq(nn), mm

       integer :: j

       cp(1) = cc(1)/bb(1) ; dq(1) = dd(1)/bb(1)

       do j = 2, nn

          mm = bb(j) - aa(j)*cp(j-1) ; cp(j) = cc(j)/mm ; dq(j) = (dd(j) - aa(j)*dq(j-1))/mm

       end do

       x(nn) = dq(nn)

       do j = nn - 1, 1, -1

          x(j) = dq(j) - cp(j)\*x(j+1)

       end do

     end subroutine thomas

     ! ======================================================== Markov-chain autocorrelation

     subroutine run_autocorr()

       real(dp), allocatable :: s(:)

       real(dp) :: x, y, z, rr, xn, yn, zn, rn, mean, c0, ct, tau, neff

       integer :: step, acc, t, i, k3

       allocate(s(n))

       call rng_seed(24680_i8)

       x = 0.5_dp ; y = 0.5_dp ; z = 0.5_dp ; rr = sqrt(x\*x + y\*y + z\*z) ; acc = 0 ; k3 = 0

       do step = 0, n + 10000 - 1

          xn = x + delta\*(rng() - 0.5_dp) ; yn = y + delta\*(rng() - 0.5_dp) ; zn = z + delta\*(rng() - 0.5_dp)

          rn = sqrt(xn\*xn + yn\*yn + zn\*zn)

          if (rng() < exp(-2.0_dp*alpha*(rn - rr))) then

             x = xn ; y = yn ; z = zn ; rr = rn

             if (step >= 10000) acc = acc + 1

          end if

          if (step >= 10000) then ; k3 = k3 + 1 ; s(k3) = -0.5_dp*alpha*alpha + (alpha - 1.0_dp)/rr ; end if

       end do

       mean = sum(s)/n ; s = s - mean ; c0 = sum(s\*s)/n

       tau = 0.5_dp ; t = 1

       do                                         ! Sokal automatic window

          ct = 0.0_dp

          do i = 1, n - t

             ct = ct + s(i)\*s(i+t)

          end do

          ct = ct/(n - t) ; tau = tau + ct/c0

          if (t >= 6.0_dp\*tau .or. t > n/10) exit

          t = t + 1

       end do

       neff = n/(2.0_dp\*tau)

       write(\*,'(a,f4.2,a,f4.2,a,i0,a,f10.6,a,f9.6,a,f7.2,a,f7.0,a,f9.6,a,f6.3)') 'alpha=', alpha, &

            ' delta=', delta, ' n=', n, ': E = ', mean, '  naive err = ', sqrt(c0/n), '  tau_int = ', tau, &

            '  N_eff = ', neff, '  err = ', sqrt(c0/neff), '  acceptance = ', real(acc,dp)/n

     end subroutine run_autocorr

   end program iter_demo

*Listing —* ``conv/conv_demo.py``

::

   #!/usr/bin/env python3

   """conv_demo.py -- convergence theory in practice (Chapter 6).

   modes

     coverage T c N R ref mode : R independent Monte Carlo replicas of the slab transmission problem

                                 (N histories each; independent streams by LCG skip-ahead, Ch. 3).

                                 Fraction of replicas whose +/-1 sigma and +/-2 sigma intervals contain

                                 the reference value 'ref', mean relative error, mean variance of the

                                 variance (VOV), fraction of replicas with zero score.

     stability T mu            : Lax equivalence demonstration for the streaming operator

                                 mu dpsi/dx + psi = 0 on a slab of optical thickness T: exit flux by

                                 explicit Euler, implicit Euler (step), diamond difference, exact.

   usage: python3 conv_demo.py coverage 2.0 0.0 1000 1000 0.1353352832366127 analog

   """

   import math

   import sys

   sys.path.insert(0, '/home/claude/lec/code/mc')

   sys.path.insert(0, '/home/claude/lec/code/rec')

   from rng import LCG48

   from rec_demo import skip_ahead

   STRIDE = 10 \* 9           # random numbers reserved per replica


   def replica(T, c, N, mode, seed):

       r = LCG48()

       r.x = seed

       s1 = s2 = s4 = 0.0

       scores = []

       for _ in range(N):

           x, mu, w, tr = 0.0, 1.0, 1.0, 0.0

           while True:

               x += -math.log(r.next()) \* mu

               if x >= T:

                   tr = w

                   break

               if x <= 0.0:

                   break

               if mode == 'analog':

                   if r.next() >= c:

                       break

               else:

                   w \*= c

                   if w < 0.1:

                       if r.next() < w / 0.5:

                           w = 0.5

                       else:

                           break

               mu = 2.0 \* r.next() - 1.0

           scores.append(tr)

       m = sum(scores) / N

       d2 = sum((s - m) \* 2 for s in scores)

       d4 = sum((s - m) \* 4 for s in scores)

       sd = math.sqrt(d2 / N / (N - 1))

       vov = d4 / d2 \* 2 - 1.0 / N if d2 > 0 else float('nan')

       return m, sd, vov


   def coverage(T, c, N, R, ref, mode):

       seed0 = 19073486328125

       in1 = in2 = zero = 0

       rel, vovs = [], []

       for k in range(R):

           m, sd, vov = replica(T, c, N, mode, skip_ahead(seed0, k \* STRIDE))

           if sd == 0.0:

               zero += 1

           in1 += abs(m - ref) <= sd

           in2 += abs(m - ref) <= 2 \* sd

           if m > 0:

               rel.append(sd / m)

           if vov == vov:

               vovs.append(vov)

       return in1 / R, in2 / R, (sum(rel) / len(rel) if rel else float('nan')), \

           (sum(vovs) / len(vovs) if vovs else float('nan')), zero / R


   def stability(T, mu):

       exact = math.exp(-T / mu)

       rows = []

       for nx in (1, 2, 4, 8, 16, 32, 64, 128, 256):

           tau = T / nx

           r = tau / mu

           rows.append((nx, tau, (1 - r) \* nx, (1 / (1 + r)) \* nx, ((1 - r / 2) / (1 + r / 2)) \* nx))

       return exact, rows


   if __name__ == '__main__':

       mode = sys.argv(1)

       if mode == 'coverage':

           T, c, N, R, ref, gm = (float(sys.argv(2)), float(sys.argv(3)), int(sys.argv(4)),

                                  int(sys.argv(5)), float(sys.argv(6)), sys.argv(7))

           f1, f2, rel, vov, z = coverage(T, c, N, R, ref, gm)

           print(f"T={T} c={c} N={N} R={R} {gm}: P(err<1s) = {f1:.3f}  P(err<2s) = {f2:.3f}  "

                 f"mean rel.err = {rel:.4f}  mean VOV = {vov:.4f}  zero-score replicas = {z:.3f}")

       elif mode == 'stability':

           T, mu = float(sys.argv(2)), float(sys.argv(3))

           exact, rows = stability(T, mu)

           print(f"T={T} mu={mu}: exact exit flux = {exact:.6e}")

           print("   nx    tau      explicit Euler      implicit (step)     diamond difference")

           for nx, tau, ex, im, dd in rows:

               print(f"  {nx:4d}  {tau:7.4f}  {ex: .6e}  {im: .6e}  {dd: .6e}")

*Listing —* ``conv/conv_demo.f90``

::

   ! conv_demo.f90 -- convergence theory in practice (Chapter 6); same modes as conv_demo.py

   !   coverage T c N R ref analog|implicit   confidence-interval coverage, VOV, zero scores

   !   stability T mu                         explicit / implicit / diamond-difference streaming

   ! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 conv_demo.f90 -o conv_demo

   program conv_demo

     use rng_mod

     implicit none

     character(len=40) :: mode, arg, gm   ! long enough for 4.539992976248485e-05

     real(dp) :: Tsl, c, ref, mu, f1, f2, rel, vov, z

     integer :: N, R

     call get_command_argument(1, mode)

     if (trim(mode) == 'coverage') then

        call get_command_argument(2, arg); read(arg,\*) Tsl

        call get_command_argument(3, arg); read(arg,\*) c

        call get_command_argument(4, arg); read(arg,\*) N

        call get_command_argument(5, arg); read(arg,\*) R

        call get_command_argument(6, arg); read(arg,\*) ref

        call get_command_argument(7, gm)

        call coverage(f1, f2, rel, vov, z)

        write(\*,'(a,f4.1,a,f3.1,a,i0,a,i0,1x,a,a,f5.3,a,f5.3,a,f6.4,a,f6.4,a,f5.3)') 'T=', Tsl, ' c=', c, &

             ' N=', N, ' R=', R, trim(gm), ': P(err<1s) = ', f1, '  P(err<2s) = ', f2, &

             '  mean rel.err = ', rel, '  mean VOV = ', vov, '  zero-score replicas = ', z

     else

        call get_command_argument(2, arg); read(arg,\*) Tsl

        call get_command_argument(3, arg); read(arg,\*) mu

        call stability()

     end if

   contains

     function mulmod48(a, b) result(p)

       integer(i8), intent(in) :: a, b

       integer(i8) :: p, a_hi, a_lo, b_hi, b_lo, mid

       a_hi = a/M24 ; a_lo = mod(a, M24) ; b_hi = b/M24 ; b_lo = mod(b, M24)

       mid = mod(a_hi*b_lo + a_lo*b_hi, M24)

       p = mod(a_lo*b_lo + mid*M24, M48)

     end function mulmod48

     function skip_ahead(x0, kin) result(xk)        ! independent streams (Chapter 3)

       integer(i8), intent(in) :: x0, kin

       integer(i8) :: xk, gk, base, kq

       gk = 1_i8 ; base = G ; kq = kin

       do while (kq > 0)

          if (mod(kq, 2_i8) == 1) gk = mulmod48(gk, base)

          base = mulmod48(base, base) ; kq = kq/2

       end do

       xk = mulmod48(gk, x0)

     end function skip_ahead

     subroutine coverage(p1, p2, mrel, mvov, pz)

       real(dp), intent(out) :: p1, p2, mrel, mvov, pz

       real(dp) :: sc(N), x, mu_, w, tr, m, d2, d4, sd, vv

       integer :: k, h, in1, in2, nz, nrel, nvov

       in1 = 0 ; in2 = 0 ; nz = 0 ; nrel = 0 ; nvov = 0 ; mrel = 0 ; mvov = 0

       do k = 0, R - 1

          state = skip_ahead(19073486328125_i8, int(k, i8)\*1000000000_i8)

          do h = 1, N

             x = 0.0_dp ; mu_ = 1.0_dp ; w = 1.0_dp ; tr = 0.0_dp

             do

                x = x - log(rng())\*mu_

                if (x >= Tsl) then ; tr = w ; exit ; end if

                if (x <= 0.0_dp) exit

                if (trim(gm) == 'analog') then

                   if (rng() >= c) exit

                else

                   w = w\*c

                   if (w < 0.1_dp) then

                      if (rng() < w/0.5_dp) then ; w = 0.5_dp ; else ; exit ; end if

                   end if

                end if

                mu_ = 2.0_dp\*rng() - 1.0_dp

             end do

             sc(h) = tr

          end do

          m = sum(sc)/N ; d2 = sum((sc - m)*2) ; d4 = sum((sc - m)*4)

          sd = sqrt(d2/N/(N - 1))

          if (sd == 0.0_dp) nz = nz + 1

          if (abs(m - ref) <= sd) in1 = in1 + 1

          if (abs(m - ref) <= 2.0_dp\*sd) in2 = in2 + 1

          if (m > 0.0_dp) then ; mrel = mrel + sd/m ; nrel = nrel + 1 ; end if

          if (d2 > 0.0_dp) then ; vv = d4/d2\*2 - 1.0_dp/N ; mvov = mvov + vv ; nvov = nvov + 1 ; end if

       end do

       p1 = real(in1, dp)/R ; p2 = real(in2, dp)/R ; pz = real(nz, dp)/R

       if (nrel > 0) mrel = mrel/nrel

       if (nvov > 0) mvov = mvov/nvov

     end subroutine coverage

     subroutine stability()

       real(dp) :: tau, rr

       integer :: nx, j

       write(\*,'(a,f4.1,a,f4.2,a,es13.6)') 'T=', Tsl, ' mu=', mu, ': exact exit flux = ', exp(-Tsl/mu)

       write(\*,'(a)') '   nx    tau      explicit Euler      implicit (step)     diamond difference'

       nx = 1

       do j = 1, 9

          tau = Tsl/nx ; rr = tau/mu

          write(\*,'(2x,i4,2x,f7.4,3(2x,es13.6))') nx, tau, (1.0_dp - rr)\*nx, (1.0_dp/(1.0_dp + rr))\*nx, &

               ((1.0_dp - rr/2)/(1.0_dp + rr/2))\*nx

          nx = 2\*nx

       end do

     end subroutine stability

   end program conv_demo

C.4 Production-code inputs (Chapter 7)
--------------------------------------

*Listing —* ``prod/scale/godiva_csas1_xsdrn.inp``

::

   =csas1

   Godiva 1-D spherical S_N (XSDRNPM) -- deterministic counterpart of godiva_csas6.inp

   ' -----------------------------------------------------------------------------

   '  Problem B, Chapter 3/4.  Multigroup (252-group ENDF/B-VII.1) discrete-ordinates

   '  k_eff of the same sphere: compare with KENO-VI to separate method error from

   '  data error.  UNTESTED here.  [VERIFY the READ MODEL block syntax against the

   '  XSDRNPM chapter of the SCALE manual for your version.]

   ' -----------------------------------------------------------------------------

   v7-252

   read composition

     u-234  1  0  4.9184-4  293  end

     u-235  1  0  4.4994-2  293  end

     u-238  1  0  2.4984-3  293  end

   end composition

   read celldata

     infhommedium 1  end           ' fast metal system: no resonance cell needed

   end celldata

   read model

     Godiva sphere

   read parm

     sn=16  icon=k  igm=252  ievt=1  ' S16 quadrature, k-eigenvalue calculation

     epsilon=1e-6  ptc=1e-6

   end parm

   read geom

     igeo=3  izm=1                 ' igeo=3: spherical geometry, 1 zone

     zoneids 1 end zone

     radius 0.0  8.7407 end radius

     zonenumbers 1 end zonenumbers

     intervals 100 end intervals   ' 100 spatial mesh intervals (refine to test convergence)

   end geom

   end model

   end

*Listing —* ``prod/scale/cf252_mavric.inp``

::

   =mavric

   Cf-252 point source in PE block with Pb shield; 15 He-3 point detectors

   ' -----------------------------------------------------------------------------

   '  Problem A, Chapter 3.  SCALE 6.2/6.3 MAVRIC = Denovo (3-D S_N adjoint) +

   '  CADIS importance map + Monaco (multigroup Monte Carlo).  This is itself a

   '  HYBRID deterministic/MC method (Chapter 4).  UNTESTED here: run by a licensed

   '  user.  [VERIFY keyword spellings against the MAVRIC/Monaco manual.]

   '  Results are per source neutron (strength = 1).

   ' -----------------------------------------------------------------------------

   v7-200n47g

   read composition

     polyethylene  1  den=0.95  1.0  293  end

     pb            2  den=11.35 1.0  293  end

     he-3          3  0  1.0014-4      293  end

     dryair        4  1.0              293  end

   end composition

   read geometry

   global unit 1

     cuboid 1   15  -15   15 -15   15 -15          ' PE block  (xmax xmin ymax ymin zmax zmin)

     cuboid 2   20   15   15 -15   15 -15          ' Pb shield

     sphere 11  2.0  origin x=25.0     y=0.0

     sphere 12  2.0  origin x=17.6777  y=17.6777

     sphere 13  2.0  origin x=0.0      y=25.0

     sphere 14  2.0  origin x=-17.6777 y=17.6777

     sphere 15  2.0  origin x=-25.0    y=0.0

     sphere 16  2.0  origin x=50.0     y=0.0

     sphere 17  2.0  origin x=35.3553  y=35.3553

     sphere 18  2.0  origin x=0.0      y=50.0

     sphere 19  2.0  origin x=-35.3553 y=35.3553

     sphere 20  2.0  origin x=-50.0    y=0.0

     sphere 21  2.0  origin x=100.0    y=0.0

     sphere 22  2.0  origin x=70.7107  y=70.7107

     sphere 23  2.0  origin x=0.0      y=100.0

     sphere 24  2.0  origin x=-70.7107 y=70.7107

     sphere 25  2.0  origin x=-100.0   y=0.0

     sphere 99  200.0

     media 1 1 1

     media 2 1 2

     media 3 1 11

     media 3 1 12

     media 3 1 13

     media 3 1 14

     media 3 1 15

     media 3 1 16

     media 3 1 17

     media 3 1 18

     media 3 1 19

     media 3 1 20

     media 3 1 21

     media 3 1 22

     media 3 1 23

     media 3 1 24

     media 3 1 25

     media 4 1 99 -1 -2 -11 -12 -13 -14 -15 -16 -17 -18 -19 -20 -21 -22 -23 -24 -25

   boundary 99

   end geometry

   read definitions

     location 1   position  25.0      0.0     0 end location

     location 2   position  17.6777  17.6777  0 end location

     location 3   position   0.0     25.0     0 end location

     location 4   position -17.6777  17.6777  0 end location

     location 5   position -25.0      0.0     0 end location

     location 6   position  50.0      0.0     0 end location

     location 7   position  35.3553  35.3553  0 end location

     location 8   position   0.0     50.0     0 end location

     location 9   position -35.3553  35.3553  0 end location

     location 10  position -50.0      0.0     0 end location

     location 11  position 100.0      0.0     0 end location

     location 12  position  70.7107  70.7107  0 end location

     location 13  position   0.0    100.0     0 end location

     location 14  position -70.7107  70.7107  0 end location

     location 15  position -100.0     0.0     0 end location

     response 1                       ' He-3 (n,p) reaction rate per He-3 atom

       nuclide=2003  reaction=103

     end response

     distribution 1                   ' Cf-252 Watt spectrum, a = 1.025 MeV, b = 2.926 /MeV

       special="wattSpectrum"

       parameters 1.025 2.926 end

     end distribution

     gridGeometry 1                   ' mesh for the Denovo adjoint calculation

       xLinear 44 -110 110

       yLinear 44 -110 110

       zLinear 12  -30  30

       xplanes -20 -15 15 20 end

       yplanes -15 15 end

     end gridGeometry

   end definitions

   read sources

     src 1

       neutron  strength=1.0

       sphere 0.0                     ' point source at the origin

       eDistributionID=1

     end src

   end sources

   read tallies

     pointDetector 1  neutron locationID=1  responseID=1 end pointDetector

     pointDetector 2  neutron locationID=2  responseID=1 end pointDetector

     pointDetector 3  neutron locationID=3  responseID=1 end pointDetector

     pointDetector 4  neutron locationID=4  responseID=1 end pointDetector

     pointDetector 5  neutron locationID=5  responseID=1 end pointDetector

     pointDetector 6  neutron locationID=6  responseID=1 end pointDetector

     pointDetector 7  neutron locationID=7  responseID=1 end pointDetector

     pointDetector 8  neutron locationID=8  responseID=1 end pointDetector

     pointDetector 9  neutron locationID=9  responseID=1 end pointDetector

     pointDetector 10 neutron locationID=10 responseID=1 end pointDetector

     pointDetector 11 neutron locationID=11 responseID=1 end pointDetector

     pointDetector 12 neutron locationID=12 responseID=1 end pointDetector

     pointDetector 13 neutron locationID=13 responseID=1 end pointDetector

     pointDetector 14 neutron locationID=14 responseID=1 end pointDetector

     pointDetector 15 neutron locationID=15 responseID=1 end pointDetector

   end tallies

   read parameters

     randomSeed=00003acdd10e3f2e

     perBatch=100000  batches=100

   end parameters

   read importanceMap

     ' CADIS: adjoint source = response at the hardest-to-reach detector

     ' (behind the Pb shield, R = 100 cm, theta = 0 deg)

     adjointSource 1

       locationID=11  responseID=1

     end adjointSource

     gridGeometryID=1

     quadrature=8  legendre=3

   end importanceMap

   end data

   end

*Listing —* ``prod/geant4/CMakeLists.txt``

::

   # Geant4 application "nsrc": Problem A (Cf-252 + PE + Pb) and Problem B (Godiva)

   # UNTESTED in the authoring environment.  Requires Geant4 >= 11.0 built with

   # GEANT4_INSTALL_DATA=ON (G4NDL neutron data) .

   #   mkdir build && cd build && cmake .. && make -j

   #   ./nsrc runA.mac      ./nsrc runB.mac

   cmake_minimum_required(VERSION 3.16)

   project(nsrc CXX)

   find_package(Geant4 REQUIRED)

   include(${Geant4_USE_FILE})

   file(GLOB sources ${PROJECT_SOURCE_DIR}/src/\*.cc)

   file(GLOB headers ${PROJECT_SOURCE_DIR}/include/\*.hh)

   include_directories(${PROJECT_SOURCE_DIR}/include)

   add_executable(nsrc nsrc.cc ${sources} ${headers})

   target_link_libraries(nsrc ${Geant4_LIBRARIES})

   foreach(m runA.mac runB.mac)

     configure_file(${PROJECT_SOURCE_DIR}/${m} ${PROJECT_BINARY_DIR}/${m} COPYONLY)

   endforeach()

*Listing —* ``prod/geant4/nsrc.cc``

::

   // nsrc.cc -- main(): builds the run manager, physics list and user actions.

   // Physics: QGSP_BIC_HP = Binary-cascade hadronics + high-precision (G4NDL,

   // ENDF-based) neutron transport below 20 MeV; G4ThermalNeutrons adds the

   // S(alpha,beta) thermal-scattering models for materials whose element is a

   // "TS_" element (here TS_H_of_Polyethylene)  [VERIFY for your Geant4 version].

   #include "G4RunManagerFactory.hh"

   #include "G4UImanager.hh"

   #include "QGSP_BIC_HP.hh"

   #include "G4ThermalNeutrons.hh"

   #include "DetectorConstruction.hh"

   #include "Actions.hh"

   #include "Randomize.hh"

   int main(int argc, char\* argv)

   {

     G4Random::setTheEngine(new CLHEP::MixMaxRng);

     auto\* run = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);

     auto\* det = new DetectorConstruction();          // geometry + materials (Problem A or B)

     run->SetUserInitialization(det);

     auto\* phys = new QGSP_BIC_HP();                   // reference physics list

     phys->RegisterPhysics(new G4ThermalNeutrons());   // thermal S(alpha,beta) for TS_ materials

     run->SetUserInitialization(phys);

     run->SetUserInitialization(new ActionInitialization(det));  // source, scoring, output

     auto\* ui = G4UImanager::GetUIpointer();

     if (argc > 1) ui->ApplyCommand(G4String("/control/execute ") + argv(1));

     delete run;

     return 0;

   }

*Listing —* ``prod/geant4/include/DetectorConstruction.hh``

::

   // DetectorConstruction.hh -- geometry/materials for Problem A or B.

   #ifndef DetectorConstruction_h

   #define DetectorConstruction_h 1

   #include "G4VUserDetectorConstruction.hh"

   #include "G4ThreeVector.hh"

   #include "globals.hh"

   #include <vector>

   class G4LogicalVolume;

   class G4GenericMessenger;

   class DetectorConstruction : public G4VUserDetectorConstruction

   {

   public:

     DetectorConstruction();

     ~DetectorConstruction() override;

     G4VPhysicalVolume\* Construct() override;

     const G4String& Problem() const { return fProblem; }        // "A" or "B"

     // detector bookkeeping shared with the scoring classes

     static constexpr int kNDet = 15;

     std::vector<G4LogicalVolume\*> detLV;                        // one per detector

     std::vector<G4double> detR, detTheta;                       // cm, degrees

     G4double DetVolume() const;                                 // cm^3

     G4double FissileVolume() const;                             // Godiva only

   private:

     G4String fProblem = "A";

     G4GenericMessenger\* fMessenger = nullptr;

   };

   #endif

*Listing —* ``prod/geant4/src/DetectorConstruction.cc``

::

   // DetectorConstruction.cc

   // Problem A: PE cube 30 cm (rho 0.95, H bound in polyethylene -> TS_H_of_Polyethylene),

   //            Pb slab 5 cm on the +x face, room air, 15 He-3 detector spheres.

   // Problem B: Godiva bare HEU sphere R = 8.7407 cm in vacuum, same 15 detectors.

   // Detector spheres: r = 2 cm, He-3 at 4 atm; centres at R = 25, 50, 100 cm and

   // theta = 0, 45, 90, 135, 180 deg (from +x, in the x-y plane).

   #include "DetectorConstruction.hh"

   #include "G4NistManager.hh"

   #include "G4Material.hh"

   #include "G4Element.hh"

   #include "G4Isotope.hh"

   #include "G4Box.hh"

   #include "G4Orb.hh"

   #include "G4LogicalVolume.hh"

   #include "G4PVPlacement.hh"

   #include "G4GenericMessenger.hh"

   #include "G4SystemOfUnits.hh"

   #include "G4PhysicalConstants.hh"

   DetectorConstruction::DetectorConstruction()

   {

     // UI command:  /nsrc/problem A|B   (must precede /run/initialize)

     fMessenger = new G4GenericMessenger(this, "/nsrc/", "problem selection");

     fMessenger->DeclareProperty("problem", fProblem, "A = Cf-252 shielded source, B = Godiva");

   }

   DetectorConstruction::~DetectorConstruction() { delete fMessenger; }

   G4double DetectorConstruction::DetVolume() const { return 4.0/3.0*pi*std::pow(2.0, 3); }

   G4double DetectorConstruction::FissileVolume() const { return 4.0/3.0*pi*std::pow(8.7407, 3); }

   G4VPhysicalVolume\* DetectorConstruction::Construct()

   {

     auto\* nist = G4NistManager::Instance();

     // ---- He-3 detector gas: 4 atm, 293.15 K -----------------------------------

     auto* iHe3 = new G4Isotope("He3", 2, 3, 3.0160293*g/mole);

     auto\* elHe3 = new G4Element("Helium3", "He3", 1);

     elHe3->AddIsotope(iHe3, 1.0);

     const G4double pHe = 4.0*atmosphere, THe = 293.15*kelvin;

     const G4double rhoHe = pHe*(3.0160293*g/mole)/(k_Boltzmann*Avogadro*THe);

     auto\* he3 = new G4Material("He3gas", rhoHe, 1, kStateGas, THe, pHe);

     he3->AddElement(elHe3, 1);

     // ---- world ------------------------------------------------------------------

     G4Material\* worldMat = (fProblem == "A") ? nist->FindOrBuildMaterial("G4_AIR")

                                              : nist->FindOrBuildMaterial("G4_Galactic");

     auto* worldS = new G4Orb("World", 200*cm);

     auto\* worldLV = new G4LogicalVolume(worldS, worldMat, "World");

     auto\* worldPV = new G4PVPlacement(nullptr, {}, worldLV, "World", nullptr, false, 0, true);

     if (fProblem == "A") {

       // polyethylene with thermal-scattering hydrogen

       auto* elH_TS = new G4Element("TS_H_of_Polyethylene", "H_PE", 1.0, 1.0079*g/mole);

       auto\* elC = nist->FindOrBuildElement("C");

       auto\* pe = new G4Material("PE_TS", 0.95\*g/cm3, 2, kStateSolid, 293.6\*kelvin);

       pe->AddElement(elH_TS, 2);

       pe->AddElement(elC, 1);

       auto\* pb = nist->FindOrBuildMaterial("G4_Pb");

       auto* blockLV = new G4LogicalVolume(new G4Box("PE", 15*cm, 15*cm, 15*cm), pe, "PE");

       new G4PVPlacement(nullptr, {}, blockLV, "PE", worldLV, false, 0, true);

       auto* shieldLV = new G4LogicalVolume(new G4Box("Pb", 2.5*cm, 15*cm, 15*cm), pb, "Pb");

       new G4PVPlacement(nullptr, G4ThreeVector(17.5\*cm, 0, 0), shieldLV, "Pb", worldLV, false, 0, true);

     } else {

       // Godiva HEU metal: atom densities (atoms/b-cm) -> mass fractions

       const G4double N(3) = {4.9184e-4, 4.4994e-2, 2.4984e-3};       // U-234, U-235, U-238

       const G4double A(3) = {234.0409521, 235.0439299, 238.0507882};  // g/mol

       auto\* elU = new G4Element("U_Godiva", "U", 3);

       elU->AddIsotope(new G4Isotope("U234", 92, 234, A(0)\*g/mole), N(0)/(N(0)+N(1)+N(2)));

       elU->AddIsotope(new G4Isotope("U235", 92, 235, A(1)\*g/mole), N(1)/(N(0)+N(1)+N(2)));

       elU->AddIsotope(new G4Isotope("U238", 92, 238, A(2)\*g/mole), N(2)/(N(0)+N(1)+N(2)));

       G4double rho = 0;                                               // g/cm3 = sum N_i A_i / N_A \* 1e24

       for (int i = 0; i < 3; ++i) rho += N(i)*1e24*A(i)/6.02214076e23;

       auto* heu = new G4Material("HEU_Godiva", rho*g/cm3, 1);

       heu->AddElement(elU, 1);

       auto* coreLV = new G4LogicalVolume(new G4Orb("Core", 8.7407*cm), heu, "Core");

       new G4PVPlacement(nullptr, {}, coreLV, "Core", worldLV, false, 0, true);

     }

     // ---- 15 detectors -------------------------------------------------------------

     const G4double radii(3) = {25., 50., 100.};

     const G4double thetas(5) = {0., 45., 90., 135., 180.};

     auto* detS = new G4Orb("Det", 2.0*cm);

     int id = 0;

     for (G4double R : radii)

       for (G4double th : thetas) {

         auto\* lv = new G4LogicalVolume(detS, he3, "Det" + std::to_string(id));

         G4ThreeVector pos(R*std::cos(th*deg)*cm, R*std::sin(th*deg)*cm, 0);

         new G4PVPlacement(nullptr, pos, lv, "Det" + std::to_string(id), worldLV, false, id, true);

         detLV.push_back(lv); detR.push_back(R); detTheta.push_back(th);

         ++id;

       }

     return worldPV;

   }

*Listing —* ``prod/geant4/include/Actions.hh``

::

   // Actions.hh -- primary generator, run/stepping actions and the action initialization.

   #ifndef Actions_h

   #define Actions_h 1

   #include "G4VUserPrimaryGeneratorAction.hh"

   #include "G4VUserActionInitialization.hh"

   #include "G4UserRunAction.hh"

   #include "G4UserSteppingAction.hh"

   #include "G4Accumulable.hh"

   #include "globals.hh"

   #include <array>

   class G4ParticleGun;

   class DetectorConstruction;

   // Isotropic point source at the origin; energy sampled from a Watt spectrum

   //   f(E) ~ exp(-E/a) sinh(sqrt(b E)),  a = 1.025 MeV, b = 2.926 /MeV (Cf-252)

   //   For Godiva the same Watt form with U-235 thermal-fission parameters is used

   //   only as the *first-generation* source (a = 0.988 MeV, b = 2.249 /MeV) (VERIFY).

   class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction

   {

   public:

     explicit PrimaryGeneratorAction(const DetectorConstruction\* det);

     ~PrimaryGeneratorAction() override;

     void GeneratePrimaries(G4Event\*) override;

   private:

     G4double SampleWatt(G4double a, G4double b) const;   // Kalos-Whitlock style rejection

     G4ParticleGun\* fGun;

     const DetectorConstruction\* fDet;

   };

   // Scoring: track-length flux estimator in each detector,  phi = sum(step length)/V,

   // plus a count of He-3(n,p) reactions, plus (Godiva) neutrons born in fission.

   class RunAction : public G4UserRunAction

   {

   public:

     explicit RunAction(const DetectorConstruction\* det);

     void BeginOfRunAction(const G4Run\*) override;

     void EndOfRunAction(const G4Run\*) override;

     void AddTrackLength(int i, G4double l) { fTL(i) += l; fTL2(i) += l\*l; }

     void AddReaction(int i) { fNP(i) += 1.0; }

     void AddFissionNeutrons(int n) { fFissN += n; }

   private:

     const DetectorConstruction\* fDet;

     std::array<G4double, 15> fTL{}, fTL2{}, fNP{};

     G4double fFissN = 0;

   };

   class SteppingAction : public G4UserSteppingAction

   {

   public:

     SteppingAction(const DetectorConstruction* det, RunAction* run) : fDet(det), fRun(run) {}

     void UserSteppingAction(const G4Step\*) override;

   private:

     const DetectorConstruction\* fDet;

     RunAction\* fRun;

   };

   class ActionInitialization : public G4VUserActionInitialization

   {

   public:

     explicit ActionInitialization(const DetectorConstruction\* det) : fDet(det) {}

     void Build() const override;

   private:

     const DetectorConstruction\* fDet;

   };

   #endif

*Listing —* ``prod/geant4/src/Actions.cc``

::

   // Actions.cc -- source sampling, scoring and output.

   #include "Actions.hh"

   #include "DetectorConstruction.hh"

   #include "G4ParticleGun.hh"

   #include "G4Neutron.hh"

   #include "G4Event.hh"

   #include "G4Run.hh"

   #include "G4Step.hh"

   #include "G4Track.hh"

   #include "G4VProcess.hh"

   #include "G4LogicalVolume.hh"

   #include "G4SystemOfUnits.hh"

   #include "G4PhysicalConstants.hh"

   #include "Randomize.hh"

   #include <fstream>

   #include <cmath>

   // ------------------------------------------------------------------ source

   PrimaryGeneratorAction::PrimaryGeneratorAction(const DetectorConstruction\* det) : fDet(det)

   {

     fGun = new G4ParticleGun(1);

     fGun->SetParticleDefinition(G4Neutron::Definition());

     fGun->SetParticlePosition(G4ThreeVector(0, 0, 0));

   }

   PrimaryGeneratorAction::~PrimaryGeneratorAction() { delete fGun; }

   // Watt sampling: draw E from the Maxwellian-like envelope g(E) ~ E^(1/2) exp(-E/a') is

   // avoided; we use the classic algorithm of the MCNP manual / Everett & Cashwell (VERIFY):

   //   K = 1 + a b/8,  L = a (K + sqrt(K^2 - 1)),  M = L/a - 1

   //   repeat: x = -ln xi1, y = -ln xi2  until (y - M(x+1))^2 <= b L x ;  E = L x

   G4double PrimaryGeneratorAction::SampleWatt(G4double a, G4double b) const

   {

     const G4double K = 1.0 + a\*b/8.0;

     const G4double L = a*(K + std::sqrt(K*K - 1.0));

     const G4double M = L/a - 1.0;

     while (true) {

       const G4double x = -std::log(G4UniformRand());

       const G4double y = -std::log(G4UniformRand());

       if ((y - M*(x + 1.0))*(y - M*(x + 1.0)) <= b*L*x) return L*x;   // MeV

     }

   }

   void PrimaryGeneratorAction::GeneratePrimaries(G4Event\* ev)

   {

     const bool A = (fDet->Problem() == "A");

     const G4double E = A ? SampleWatt(1.025, 2.926) : SampleWatt(0.988, 2.249);

     // isotropic direction

     const G4double mu = 2.0*G4UniformRand() - 1.0, ph = twopi*G4UniformRand();

     const G4double st = std::sqrt(1.0 - mu\*mu);

     fGun->SetParticleMomentumDirection(G4ThreeVector(st*std::cos(ph), st*std::sin(ph), mu));

     fGun->SetParticleEnergy(E\*MeV);

     if (!A) {   // Godiva: start uniformly inside the sphere (r = R xi^(1/3))

       const G4double r = 8.7407*cm*std::cbrt(G4UniformRand());

       const G4double m2 = 2.0*G4UniformRand() - 1.0, p2 = twopi*G4UniformRand();

       const G4double s2 = std::sqrt(1.0 - m2\*m2);

       fGun->SetParticlePosition(G4ThreeVector(r\*s2\*std::cos(p2), r\*s2\*std::sin(p2), r\*m2));

     }

     fGun->GeneratePrimaryVertex(ev);

   }

   // ------------------------------------------------------------------ scoring

   RunAction::RunAction(const DetectorConstruction\* det) : fDet(det) {}

   void RunAction::BeginOfRunAction(const G4Run\*) { fTL.fill(0); fTL2.fill(0); fNP.fill(0); fFissN = 0; }

   void RunAction::EndOfRunAction(const G4Run\* run)

   {

     const G4double N = run->GetNumberOfEvent();

     if (N == 0) return;

     const G4double V = fDet->DetVolume();                       // cm^3

     std::ofstream out("nsrc_problem" + fDet->Problem() + ".csv");

     out << "R_cm,theta_deg,flux_per_src_cm-2,rel_err_approx,He3np_per_src\n";

     for (int i = 0; i < 15; ++i) {

       const G4double phi = fTL(i)/cm/V/N;                       // track-length estimator

       // per-step variance (approximate: ignores correlation of steps within a history)

       const G4double m1 = fTL(i)/cm/N, m2 = fTL2(i)/(cm\*cm)/N;

       const G4double rel = (m1 > 0) ? std::sqrt(std::max(0.0, m2 - m1\*m1)/N)/m1 : 0.0;

       out << fDet->detR(i) << "," << fDet->detTheta(i) << "," << phi << "," << rel << ","

           << fNP(i)/N << "\n";

     }

     if (fDet->Problem() == "B")   // first-generation multiplication (NOT the fundamental-mode k)

       out << "# fission neutrons per source neutron (k_1 estimate) = " << fFissN/N << "\n";

     G4cout << "nsrc: results written for problem " << fDet->Problem() << G4endl;

   }

   void SteppingAction::UserSteppingAction(const G4Step\* step)

   {

     const G4Track\* tr = step->GetTrack();

     if (tr->GetDefinition() != G4Neutron::Definition()) {

       return;

     }

     auto\* lv = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetLogicalVolume();

     for (int i = 0; i < 15; ++i)

       if (lv == fDet->detLV(i)) {

         fRun->AddTrackLength(i, step->GetStepLength());

         const G4VProcess\* p = step->GetPostStepPoint()->GetProcessDefinedStep();

         if (p && p->GetProcessName() == "neutronInelastic") fRun->AddReaction(i);  // He-3(n,p)

         break;

       }

     // Godiva: count secondary neutrons created by fission

     const G4VProcess\* p = step->GetPostStepPoint()->GetProcessDefinedStep();

     if (p && p->GetProcessName() == "nFission")

       for (const auto* sec : *step->GetSecondaryInCurrentStep())

         if (sec->GetDefinition() == G4Neutron::Definition()) fRun->AddFissionNeutrons(1);

   }

   void ActionInitialization::Build() const

   {

     auto\* run = new RunAction(fDet);

     SetUserAction(new PrimaryGeneratorAction(fDet));

     SetUserAction(run);

     SetUserAction(new SteppingAction(fDet, run));

   }

*Listing —* ``prod/geant4/runA.mac``

::

   # runA.mac -- Problem A: Cf-252 in polyethylene with Pb shield

   /control/verbose 1

   /run/verbose 1

   /nsrc/problem A

   /run/initialize

   /random/setSeeds 12345 67890

   /run/beamOn 10000000