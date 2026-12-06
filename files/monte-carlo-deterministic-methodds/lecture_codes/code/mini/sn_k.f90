! sn_k.f90 -- S_N k-eigenvalue of a slab, diamond difference.  Hook: SOURCE - SWEEP - SUM - UPDATE
program sn_k
  implicit none
  integer, parameter :: dp = kind(1d0), NX = 200, NQ = 16
  real(dp), parameter :: nu = 2.70_dp, sf = 0.065280_dp, sc = 0.013056_dp, ss = 0.248064_dp
  real(dp), parameter :: st = sf + sc + ss, a = 2.872934_dp, pi = acos(-1d0)
  real(dp) :: mu(NQ), w(NQ), xg(NQ/2), wg(NQ/2), phi(NX), new(NX), q(NX), ex(NQ)
  real(dp) :: dx, k, knew, c, pin, pc
  integer :: it, m, i, i0, i1, di
  call gauss(NQ/2, xg, wg)                                   ! double-Gauss set
  mu(1:NQ/2) = -(xg(NQ/2:1:-1) + 1)/2; mu(NQ/2+1:) = (xg + 1)/2
  w(1:NQ/2) = wg(NQ/2:1:-1)/2;         w(NQ/2+1:) = wg/2
  dx = a/NX; phi = 1; k = 1
  do it = 1, 5000
     q = 0.5_dp*(ss + nu*sf/k)*phi                           ! SOURCE
     new = 0
     do m = 1, NQ                                            ! SWEEP
        c = 2*abs(mu(m))/dx
        if (mu(m) < 0) then; pin = 0; i0 = NX; i1 = 1; di = -1
        else; pin = ex(NQ + 1 - m); i0 = 1; i1 = NX; di = 1; end if
        do i = i0, i1, di
           pc = (q(i) + c*pin)/(st + c); pin = 2*pc - pin
           new(i) = new(i) + w(m)*pc                         ! SUM
        end do
        ex(m) = pin
     end do
     knew = k*sum(new)/sum(phi); phi = new                   ! UPDATE
     if (abs(knew - k) < 1d-10) exit
     k = knew
  end do
  print '(a,i0,a,i0,a,f10.7,a,i0,a)', 'S', NQ, ' double-Gauss, ', NX, ' cells: k = ', knew, &
        '  (', it, ' iterations; exact 1)'
contains
  subroutine gauss(n, x, wt)                                 ! Gauss-Legendre by Newton on P_n
    integer, intent(in) :: n
    real(dp), intent(out) :: x(n), wt(n)
    real(dp) :: z, p0, p1, p2, dp1
    integer :: j, l, it2
    do j = 1, n
       z = cos(pi*(j - 0.25_dp)/(n + 0.5_dp))
       do it2 = 1, 50
          p0 = 1; p1 = z
          do l = 2, n; p2 = ((2*l - 1)*z*p1 - (l - 1)*p0)/l; p0 = p1; p1 = p2; end do
          dp1 = n*(z*p1 - p0)/(z*z - 1); z = z - p1/dp1
       end do
       x(n + 1 - j) = z; wt(n + 1 - j) = 2/((1 - z*z)*dp1*dp1)
    end do
  end subroutine
end program
