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
    character(len=*), intent(in) :: name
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
       x = cos(PI*(i - 1 + 0.75_dp)/(N + 0.5_dp))
       do it = 1, 100
          p0 = 1.0_dp ; p1 = x
          do n2 = 2, N
             p2 = ((2*n2 - 1)*x*p1 - (n2 - 1)*p0)/n2
             p0 = p1 ; p1 = p2
          end do
          dpn = N*(x*p1 - p0)/(x*x - 1.0_dp)
          dx = p1/dpn ; x = x - dx
          if (abs(dx) < 1.0e-15_dp) exit
       end do
       mu(i) = x ; w(i) = 2.0_dp/((1.0_dp - x*x)*dpn*dpn)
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
    character(len=*), intent(in) :: kind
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
       am = abs(mu(m)) ; c2 = 2.0_dp*am/dx ; pin = 0.0_dp
       do i = nx, 1, -1
          pc = (q(i) + c2*pin)/(sig_t + c2)
          pout = 2.0_dp*pc - pin
          phi(i) = phi(i) + w(m)*pc
          phie(i-1) = phie(i-1) + w(m)*pout
          pin = pout
       end do
       psl(m) = pin ; Jl = Jl + w(m)*am*pin
    end do
    do m = N/2 + 1, N                     ! mu > 0, left -> right
       am = mu(m) ; c2 = 2.0_dp*am/dx
       pin = 0.0_dp
       if (reflect) pin = psl(N + 1 - m)
       phie(0) = phie(0) + w(m)*pin
       do i = 1, nx
          pc = (q(i) + c2*pin)/(sig_t + c2)
          pout = 2.0_dp*pc - pin
          phi(i) = phi(i) + w(m)*pc
          phie(i) = phie(i) + w(m)*pout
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
       m = b(i) - a(i)*cp(i-1)
       cp(i) = c(i)/m ; dpp(i) = (d(i) - a(i)*dpp(i-1))/m
    end do
    x(n) = dpp(n)
    do i = n - 1, 1, -1
       x(i) = dpp(i) - cp(i)*x(i+1)
    end do
  end subroutine thomas

  subroutine dsa_correction(nx, dx, sig_t, sig_a, R, reflect, f)
    integer, intent(in) :: nx
    real(dp), intent(in) :: dx, sig_t, sig_a, R(nx)
    logical, intent(in) :: reflect
    real(dp), intent(out) :: f(nx)
    real(dp) :: a(nx), b(nx), c(nx), D, cc, gb
    D = 1.0_dp/(3.0_dp*sig_t) ; cc = D/dx**2
    gb = (2.0_dp*D/dx)*0.5_dp/(0.5_dp + 2.0_dp*D/dx)/dx
    a = -cc ; b = 2.0_dp*cc + sig_a ; c = -cc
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
          call dsa_correction(nx, dx, sig_t, sig_t - sig_s, sig_s*(phih - phi), reflect, f)
          phih = phih + f
       end if
       err = maxval(abs(phih - phi))
       if (err_old > 0.0_dp) rho = err/err_old
       err_old = err
       phi = phih
       if (err < tol*max(maxval(abs(phi)), 1.0e-300_dp)) exit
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

  call getarg_d(1, mode)
  select case (trim(mode))
  case ('keff')
     call getarg_d(2, arg); read(arg,*) a
     call getarg_d(3, arg); read(arg,*) N
     call getarg_d(4, arg); read(arg,*) nx
     kind = 'gl'; if (command_argument_count() > 4) call getarg_d(5, kind)
     mat = 'PUb'; if (command_argument_count() > 5) call getarg_d(6, mat)
     call set_material(mat, nu, SIG_F, SIG_C, SIG_S, SIG_T)
     allocate(mu(N), w(N), phi(nx), phin(nx), phie(0:nx), S(nx))
     call quadrature(N, kind, mu, w)
     dx = a/nx ; phi = 1.0_dp ; k = 1.0_dp ; inner = 0
     do outer = 1, 2000
        S = nu*SIG_F*phi/k
        call source_iteration(nx, dx, SIG_T, SIG_S, S, N, mu, w, .true., .false., &
                              1.0e-11_dp, phin, phie, Jr, Jl, its, rho)
        inner = inner + its
        kn = k*sum(phin)/sum(phi) ; dk = abs(kn - k)
        k = kn ; phi = phin
        if (dk < 1.0e-10_dp .and. outer > 2) exit
     end do
     write(*,'(a,i0,a,a,a,i0,a,f12.8,a,i0,a,i0)') 'S', N, '-', trim(kind), '  cells=', nx, &
          '  k_eff = ', k, '   outer=', outer, ' inner=', inner
     write(*,'(a)', advance='no') 'phi(r)/phi(0) at r/rc = .25 .5 .75 1 :'
     do i = 1, 4
        frac = 0.25_dp*i ; jj = frac*nx ; jlo = int(jj)
        if (real(jlo,dp) == jj) then
           val = phie(jlo)
        else
           val = phie(jlo) + (jj - jlo)*(phie(jlo+1) - phie(jlo))
        end if
        write(*,'(f10.7)', advance='no') val/phie(0)
     end do
     write(*,*)
  case ('beam')
     call getarg_d(2, arg); read(arg,*) T
     call getarg_d(3, arg); read(arg,*) c
     call getarg_d(4, arg); read(arg,*) N
     call getarg_d(5, arg); read(arg,*) nx
     allocate(mu(N), w(N), phi(nx), phie(0:nx), S(nx))
     call gauss_legendre(N, mu, w)
     dx = T/nx
     do i = 1, nx                         ! first-collision source
        S(i) = c*(exp(-(i-1)*dx) - exp(-i*dx))/dx
     end do
     call source_iteration(nx, dx, 1.0_dp, c, S, N, mu, w, .false., .false., 1.0e-10_dp, &
                           phi, phie, Jr, Jl, its, rho)
     write(*,'(a,i0,a,i0,a,f10.6,a,f10.6,a,i0,a)') 'S', N, ' cells=', nx, &
          '  transmission = ', exp(-T) + Jr, '  reflection = ', Jl, '  (SI its=', its, ')'
  case ('fixed')
     call getarg_d(2, arg); read(arg,*) L
     call getarg_d(3, arg); read(arg,*) c
     call getarg_d(4, arg); read(arg,*) N
     call getarg_d(5, arg); read(arg,*) nx
     dsa = .false.
     if (command_argument_count() > 5) then
        call getarg_d(6, arg); dsa = (trim(arg) == 'dsa')
     end if
     allocate(mu(N), w(N), phi(nx), phie(0:nx), S(nx))
     call gauss_legendre(N, mu, w)
     dx = L/nx ; S = 1.0_dp
     call source_iteration(nx, dx, 1.0_dp, c, S, N, mu, w, .false., dsa, 1.0e-8_dp, &
                           phi, phie, Jr, Jl, its, rho)
     write(*,'(a,i0,a,i0,a,f5.3,a,l1,a,i0,a,f7.4,a,f12.6)') 'S', N, ' cells=', nx, ' c=', c, &
          ' DSA=', dsa, '  iterations=', its, '  spectral radius ~ ', rho, &
          '   phi(mid) = ', phi(nx/2 + 1)
  end select

contains

  subroutine getarg_d(i, a)
    ! i-th command-line argument; with no arguments the documented example is used
    integer, intent(in) :: i
    character(len=*), intent(out) :: a
    character(len=*), parameter :: DEFAULT_ARGS = 'keff 2.256751 16 200 gl PUb'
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
end program sn_slab
