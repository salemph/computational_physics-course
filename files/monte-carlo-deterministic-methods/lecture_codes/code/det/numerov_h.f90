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
  call getarg_d(1, arg); read(arg,*) l
  call getarg_d(2, arg); read(arg,*) Rmax
  call getarg_d(3, arg); read(arg,*) N
  do nq = l + 1, l + 3
     lo = -1.0_dp ; hi = -1.0e-6_dp
     do k = 1, 100
        mid = 0.5_dp*(lo + hi)
        if (shoot(mid) > nq - l - 1) then ; hi = mid ; else ; lo = mid ; end if
     end do
     E = 0.5_dp*(lo + hi)
     write(*,'(a,i0,a,i0,a,f14.10,a,f14.10,a,es10.3)') 'n=', nq, ' l=', l, &
          ': E_Numerov = ', E, '  exact = ', -0.5_dp/nq**2, '  err = ', E + 0.5_dp/nq**2
  end do
contains
  real(dp) function f(r, En)
    real(dp), intent(in) :: r, En
    f = l*(l+1)/(r*r) - 2.0_dp/r - 2.0_dp*En
  end function f
  integer function shoot(En)
    real(dp), intent(in) :: En
    real(dp) :: h, u0, u1, u2, f0, f1, f2, g0
    integer :: i
    h = Rmax/N ; u0 = 0.0_dp ; u1 = h**(l+1)*(1.0_dp - h/(l+1))   ! series start
    g0 = 0.0_dp ; if (l == 0) g0 = -2.0_dp      ! lim f*u at r = 0
    f1 = f(h, En) ; shoot = 0
    do i = 1, N - 1
       f2 = f((i+1)*h, En)
       if (i == 1) then
          u2 = (2*u1*(1 + 5*h*h*f1/12) + h*h*g0/12)/(1 - h*h*f2/12)
       else
          f0 = f((i-1)*h, En)
          u2 = (2*u1*(1 + 5*h*h*f1/12) - u0*(1 - h*h*f0/12))/(1 - h*h*f2/12)
       end if
       if (u2*u1 < 0.0_dp) shoot = shoot + 1
       u0 = u1 ; u1 = u2 ; f1 = f2
       if (abs(u1) > 1.0e250_dp) then ; u0 = u0*1.0e-250_dp ; u1 = u1*1.0e-250_dp ; end if
    end do
  end function shoot

  subroutine getarg_d(i, a)
    ! i-th command-line argument; with no arguments the documented example is used
    integer, intent(in) :: i
    character(len=*), intent(out) :: a
    character(len=*), parameter :: DEFAULT_ARGS = '0 60 6000'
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
end program numerov_h
