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

  call getarg_d(1, mode)
  select case (trim(mode))
  case ('wielandt')
     call getarg_d(2, arg); read(arg,*) a
     call getarg_d(3, arg); read(arg,*) off
     call run_wielandt(a, off, 400)
  case ('gmres')
     call getarg_d(2, arg); read(arg,*) L
     call getarg_d(3, arg); read(arg,*) c
     call getarg_d(4, arg); read(arg,*) nq
     call getarg_d(5, arg); read(arg,*) nx
     call getarg_d(6, arg); read(arg,*) m
     allocate(mu(nq), w(nq))
     call gauss_legendre(nq, mu, w)
     call run_gmres()
  case ('autocorr')
     call getarg_d(2, arg); read(arg,*) alpha
     call getarg_d(3, arg); read(arg,*) delta
     call getarg_d(4, arg); read(arg,*) n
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
    D = 1.0_dp/(3.0_dp*ST) ; SA = SF + SCp ; h = ah/nc
    area = 1.0_dp
    vol = h
    av = 0 ; bv = 0 ; cv = 0
    do i = 1, nc
       bv(i) = SA*vol(i)
       if (i > 1)  then ; t = D*area(i-1)/h ; av(i) = -t ; bv(i) = bv(i) + t ; end if
       if (i < nc) then ; t = D*area(i)/h   ; cv(i) = -t ; bv(i) = bv(i) + t ; end if
    end do
    g = (2.0_dp*D/h)*0.5_dp/(0.5_dp + 2.0_dp*D/h)
    bv(nc) = bv(nc) + g*area(nc)
    do imode = 1, 2
       phi = 1.0_dp ; k = 1.0_dp ; it = 0
       do
          it = it + 1
          Fphi = NUv*SF*phi*vol
          if (imode == 1) then
             call thomas(nc, av, bv, cv, Fphi/k, psi)
             kn = k*sum(NUv*SF*psi*vol)/sum(Fphi)
          else
             ke = k + ke_off
             bs = bv - NUv*SF*vol/ke                ! A - F/k_e
             call thomas(nc, av, bs, cv, Fphi, psi)
             muw = sum(Fphi)/sum(NUv*SF*psi*vol)     ! = 1/k - 1/k_e
             kn = 1.0_dp/(muw + 1.0_dp/ke)
          end if
          s = sum(psi) ; phi = psi/s*nc
          if (abs(kn - k) < 1.0e-10_dp .and. it > 2) then ; k = kn ; exit ; end if
          k = kn
       end do
       if (imode == 1) then
          write(*,'(a,f14.10,a,i0)') 'power    : k = ', k, '   iterations = ', it
       else
          write(*,'(a,f14.10,a,i0)') 'wielandt : k = ', k, '   iterations = ', it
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
       z = cos(PI*(i - 1 + 0.75_dp)/(nn + 0.5_dp))
       do it = 1, 100
          p0 = 1.0_dp ; p1 = z
          do k2 = 2, nn
             p2 = ((2*k2 - 1)*z*p1 - (k2 - 1)*p0)/k2 ; p0 = p1 ; p1 = p2
          end do
          dpn = nn*(z*p1 - p0)/(z*z - 1.0_dp) ; dz = p1/dpn ; z = z - dz
          if (abs(dz) < 1.0e-15_dp) exit
       end do
       x(i) = z ; wt(i) = 2.0_dp/((1.0_dp - z*z)*dpn*dpn)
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
       am = abs(mu(k2)) ; c2 = 2.0_dp*am/dx ; pin = 0.0_dp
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
    call sweep_iso(c*v, out)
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
       call sweep_iso(c*xs, kx) ; xn = b + kx
       err = maxval(abs(xn - xs)) ; xs = xn
       if (err < 1.0e-8_dp*maxval(abs(xs))) exit
    end do
    xg = 0.0_dp ; sweeps = 0 ; bnorm = sqrt(sum(b*b))   ! ---- GMRES(m)
    do restart = 1, 500
       call applyA(xg, r) ; r = b - r ; sweeps = sweeps + 1
       beta = sqrt(sum(r*r))
       if (beta < 1.0e-8_dp*bnorm) exit
       V = 0 ; H = 0 ; gv = 0 ; gv(1) = beta ; V(:,1) = r/beta ; jend = m
       do j = 1, m
          call applyA(V(:,j), wv) ; sweeps = sweeps + 1
          do i = 1, j                           ! modified Gram-Schmidt
             H(i,j) = sum(wv*V(:,i)) ; wv = wv - H(i,j)*V(:,i)
          end do
          H(j+1,j) = sqrt(sum(wv*wv))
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
          if (abs(gv(j+1)) < 1.0e-8_dp*bnorm) then ; jend = j ; exit ; end if
       end do
       do i = jend, 1, -1                       ! back substitution
          y(i) = gv(i)
          do kk = i + 1, jend
             y(i) = y(i) - H(i,kk)*y(kk)
          end do
          y(i) = y(i)/H(i,i)
       end do
       do i = 1, jend
          xg = xg + y(i)*V(:,i)
       end do
    end do
    write(*,'(a,f6.1,a,f6.4,a,i0,a,i0,a,i0,a,f12.6,a,i0,a,i0,a,f12.6)') 'L=', L, ' c=', c, ' S', nq, &
         ' cells=', nx, ': SI sweeps = ', its, '   phi(mid) = ', xs(nx/2+1), '   |   GMRES(', m, &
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
       x(j) = dq(j) - cp(j)*x(j+1)
    end do
  end subroutine thomas

  ! ======================================================== Markov-chain autocorrelation
  subroutine run_autocorr()
    real(dp), allocatable :: s(:)
    real(dp) :: x, y, z, rr, xn, yn, zn, rn, mean, c0, ct, tau, neff
    integer :: step, acc, t, i, k3
    allocate(s(n))
    call rng_seed(24680_i8)
    x = 0.5_dp ; y = 0.5_dp ; z = 0.5_dp ; rr = sqrt(x*x + y*y + z*z) ; acc = 0 ; k3 = 0
    do step = 0, n + 10000 - 1
       xn = x + delta*(rng() - 0.5_dp) ; yn = y + delta*(rng() - 0.5_dp) ; zn = z + delta*(rng() - 0.5_dp)
       rn = sqrt(xn*xn + yn*yn + zn*zn)
       if (rng() < exp(-2.0_dp*alpha*(rn - rr))) then
          x = xn ; y = yn ; z = zn ; rr = rn
          if (step >= 10000) acc = acc + 1
       end if
       if (step >= 10000) then ; k3 = k3 + 1 ; s(k3) = -0.5_dp*alpha*alpha + (alpha - 1.0_dp)/rr ; end if
    end do
    mean = sum(s)/n ; s = s - mean ; c0 = sum(s*s)/n
    tau = 0.5_dp ; t = 1
    do                                         ! Sokal automatic window
       ct = 0.0_dp
       do i = 1, n - t
          ct = ct + s(i)*s(i+t)
       end do
       ct = ct/(n - t) ; tau = tau + ct/c0
       if (t >= 6.0_dp*tau .or. t > n/10) exit
       t = t + 1
    end do
    neff = n/(2.0_dp*tau)
    write(*,'(a,f4.2,a,f4.2,a,i0,a,f10.6,a,f9.6,a,f7.2,a,f7.0,a,f9.6,a,f6.3)') 'alpha=', alpha, &
         ' delta=', delta, ' n=', n, ': E = ', mean, '  naive err = ', sqrt(c0/n), '  tau_int = ', tau, &
         '  N_eff = ', neff, '  err = ', sqrt(c0/neff), '  acceptance = ', real(acc,dp)/n
  end subroutine run_autocorr

  subroutine getarg_d(i, a)
    ! i-th command-line argument; with no arguments the documented example is used
    integer, intent(in) :: i
    character(len=*), intent(out) :: a
    character(len=*), parameter :: DEFAULT_ARGS = 'gmres 100 0.999 8 1000 20'
    character(len=len(DEFAULT_ARGS)) :: buf
    character(len=64) :: w(16)
    if (command_argument_count() == 0) then
       buf = DEFAULT_ARGS
       read(buf, *) w(1:i)
       a = w(i)
    else
       call get_command_argument(i, a)
    end if
  end subroutine getarg_d
end program iter_demo
