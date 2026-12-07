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

  call getarg_d(1, arg); read(arg,*) l
  call getarg_d(2, arg); read(arg,*) Rmax
  call getarg_d(3, arg); read(arg,*) N
  allocate(r(N), d(N), u(N,NEV), ue(N))
  h = Rmax/(N + 1)
  do i = 1, N
     r(i) = i*h
     d(i) = 1.0_dp/h**2 + l*(l+1)/(2.0_dp*r(i)**2) - 1.0_dp/r(i)
  end do
  eoff = -0.5_dp/h**2

  do j = 1, NEV                       ! j-th smallest eigenvalue by bisection
     lo = -1.0_dp ; hi = 1.0_dp
     do k = 1, 200
        mid = 0.5_dp*(lo + hi)
        if (count_below(mid) >= j) then ; hi = mid ; else ; lo = mid ; end if
     end do
     E(j) = 0.5_dp*(lo + hi)
     call inverse_iteration(E(j) + 1.0e-10_dp, u(:,j))
  end do

  write(*,'(a,i0,a,f6.1,a,i0,a,f8.5)') 'l=', l, ' R_max=', Rmax, ' N=', N, ' h=', h
  do j = 1, NEV
     nq = j + l
     call u_exact(nq, l, ue)
     if (sum(u(1:max(3,N/50),j)) < 0.0_dp) u(:,j) = -u(:,j)
     write(*,'(a,i0,a,f12.8,a,f12.8,a,es10.3,a,f13.10,a,es10.3)') 'n=', nq, ': E_FD = ', E(j), &
          '  exact = ', -0.5_dp/nq**2, '  err = ', E(j) + 0.5_dp/nq**2, '  norm = ', &
          h*sum(u(:,j)**2), '  ||u-u_ex||_2 = ', sqrt(h*sum((u(:,j) - ue)**2))
  end do
  maxov = 0.0_dp
  do i = 1, NEV
     do j = i + 1, NEV
        ov = h*sum(u(:,i)*u(:,j)) ; maxov = max(maxov, abs(ov))
     end do
  end do
  write(*,'(a,es10.3)') 'max |<u_i|u_j>| (i != j) = ', maxov
contains
  integer function count_below(x)      ! Sturm count: # eigenvalues < x
    real(dp), intent(in) :: x
    real(dp) :: q
    integer :: m
    count_below = 0 ; q = d(1) - x
    if (q < 0.0_dp) count_below = 1
    do m = 2, N
       if (q == 0.0_dp) q = 1.0e-300_dp
       q = (d(m) - x) - eoff*eoff/q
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
          m = (d(i2) - shift) - eoff*cp(i2-1)
          cp(i2) = eoff/m ; dq(i2) = (v(i2) - eoff*dq(i2-1))/m
       end do
       v(N) = dq(N)
       do i2 = N - 1, 1, -1
          v(i2) = dq(i2) - cp(i2)*v(i2+1)
       end do
       v = v/sqrt(h*sum(v*v))
    end do
  end subroutine inverse_iteration

  subroutine u_exact(nn, ll, out)       ! u = r R_nl, Laguerre by DLMF 18.9.13
    integer, intent(in) :: nn, ll
    real(dp), intent(out) :: out(N)
    real(dp) :: alpha, norm, rho, l0, l1, l2
    integer :: i3, kk, p
    alpha = 2*ll + 1 ; p = nn - ll - 1
    norm = sqrt((2.0_dp/nn)**3*gamma(real(p+1,dp))/(2.0_dp*nn*gamma(real(nn+ll+1,dp))))
    do i3 = 1, N
       rho = 2.0_dp*r(i3)/nn
       l0 = 1.0_dp ; l1 = 1.0_dp + alpha - rho
       if (p == 0) then
          l1 = 1.0_dp
       else
          do kk = 1, p - 1
             l2 = ((2*kk + alpha + 1 - rho)*l1 - (kk + alpha)*l0)/(kk + 1)
             l0 = l1 ; l1 = l2
          end do
       end if
       out(i3) = r(i3)*norm*exp(-r(i3)/nn)*rho**ll*l1
    end do
  end subroutine u_exact

  subroutine getarg_d(i, a)
    ! i-th command-line argument; with no arguments the documented example is used
    integer, intent(in) :: i
    character(len=*), intent(out) :: a
    character(len=*), parameter :: DEFAULT_ARGS = '0 60 2000'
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
end program fd_hydrogen
