! fd_h.f90 -- hydrogen by finite differences, eigenvalues by Sturm bisection.  Hook: GRID - MATRIX - SOLVE - CHECK
program fd_h
  implicit none
  integer, parameter :: dp = kind(1d0), n = 2000, l = 0
  real(dp), parameter :: R = 60
  real(dp) :: h, d(n), e2, lo, hi, mid
  integer :: i, j
  h = R/(n + 1)
  do i = 1, n                                                 ! GRID and MATRIX
     d(i) = 1/h**2 + l*(l + 1)/(2*(i*h)**2) - 1/(i*h)
  end do
  e2 = (0.5_dp/h**2)**2                                       ! (off-diagonal)^2
  do j = 1, 4                                                 ! SOLVE: j-th eigenvalue
     lo = -1; hi = 0
     do i = 1, 60
        mid = (lo + hi)/2
        if (count_below(mid) >= j) then; hi = mid; else; lo = mid; end if
     end do
     print '(a,i0,a,f11.6,a,f11.6)', 'E', j, ' = ', mid, '   exact ', -0.5_dp/(j + l)**2   ! CHECK
  end do
contains
  integer function count_below(lam)        ! Sturm sequence: number of negative pivots of H - lam*I
    real(dp), intent(in) :: lam
    real(dp) :: qq
    integer :: i
    count_below = 0; qq = 1
    do i = 1, n
       if (i == 1) then; qq = d(1) - lam; else; qq = (d(i) - lam) - e2/qq; end if
       if (qq == 0) qq = 1d-300
       if (qq < 0) count_below = count_below + 1
    end do
  end function
end program
