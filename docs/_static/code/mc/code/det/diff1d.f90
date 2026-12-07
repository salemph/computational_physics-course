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

  call getarg_d(1, geom)
  call getarg_d(2, arg); read(arg,*) R
  call getarg_d(3, mat)
  call set_material(mat, nu, SIG_F, SIG_C, SIG_S, SIG_T)
  SIG_A = SIG_F + SIG_C ; D = 1.0_dp/(3.0_dp*SIG_T)
  call getarg_d(4, arg); read(arg,*) nx
  allocate(a(nx), b(nx), c(nx), vol(nx), area(0:nx), phi(nx), phin(nx), src(nx))
  m = 2 ; if (trim(geom) == 'slab') m = 0
  h = R/nx
  do i = 0, nx
     area(i) = (i*h)**m
  end do
  do i = 1, nx
     vol(i) = (((i)*h)**(m+1) - ((i-1)*h)**(m+1))/(m+1)
  end do
  a = 0 ; b = 0 ; c = 0
  do i = 1, nx
     b(i) = SIG_A*vol(i)
     if (i > 1)  then ; t = D*area(i-1)/h ; a(i) = -t ; b(i) = b(i) + t ; end if
     if (i < nx) then ; t = D*area(i)/h   ; c(i) = -t ; b(i) = b(i) + t ; end if
  end do
  g = (2.0_dp*D/h)*0.5_dp/(0.5_dp + 2.0_dp*D/h)
  b(nx) = b(nx) + g*area(nx)

  phi = 1.0_dp ; k = 1.0_dp
  do it = 1, 100000
     src = nu*SIG_F*phi*vol/k
     call thomas(nx, a, b, c, src, phin)
     fo = sum(nu*SIG_F*phi*vol) ; fn = sum(nu*SIG_F*phin*vol)
     kn = k*fn/fo
     if (abs(kn - k) < 1.0e-12_dp) then ; k = kn ; phi = phin ; exit ; end if
     k = kn ; phi = phin
  end do

  ! exact eigenvalue of the diffusion model by bisection
  lo = 1.0e-9_dp
  if (m == 0) then ; hi = acos(-1.0_dp)/(2*R) - 1.0e-12_dp
  else             ; hi = acos(-1.0_dp)/R - 1.0e-12_dp ; end if
  do i = 1, 200
     mid = 0.5_dp*(lo + hi)
     if (f(lo)*f(mid) <= 0.0_dp) then ; hi = mid ; else ; lo = mid ; end if
  end do
  Bk = 0.5_dp*(lo + hi) ; ke = nu*SIG_F/(SIG_A + D*Bk*Bk)
  write(*,'(a,a,f9.6,a,a,a,i0,a,f12.8,a,f12.8,a,f9.6,a,i0)') trim(geom), ' R=', R, &
       ' mat=', trim(mat), ' cells=', nx, ': k_FV = ', k, '  k_exact(diffusion) = ', ke, &
       '  B = ', Bk, '  power its = ', it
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

  real(dp) function f(x)
    real(dp), intent(in) :: x
    if (m == 0) then
       f = tan(x*R) - 1.0_dp/(2*D*x)
    else
       f = 1.0_dp - x*R/tan(x*R) - R/(2*D)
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
       mm = bb(j) - aa(j)*cp(j-1)
       cp(j) = cc(j)/mm ; dq(j) = (dd(j) - aa(j)*dq(j-1))/mm
    end do
    x(n) = dq(n)
    do j = n - 1, 1, -1
       x(j) = dq(j) - cp(j)*x(j+1)
    end do
  end subroutine thomas

  subroutine getarg_d(i, a)
    ! i-th command-line argument; with no arguments the documented example is used
    integer, intent(in) :: i
    character(len=*), intent(out) :: a
    character(len=*), parameter :: DEFAULT_ARGS = 'sphere 7.428998 Ua 400'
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
end program diff1d
