! vmc_h.f90 -- variational Monte Carlo for hydrogen.  Hook: STEP - TEST - ACCEPT - AVERAGE
program vmc_h
  implicit none
  integer, parameter :: dp = kind(1d0), NS = 100000, NEQ = 5000, NB = 95
  real(dp) :: r(3), rn(3), xi(3), alpha, el, b(NB), m
  integer :: n, ia, ib, bl
  call random_seed()
  do ia = 0, 2
     alpha = 0.8_dp + 0.2_dp*ia; r = [1d0, 0d0, 0d0]; b = 0
     bl = (NS - NEQ)/NB
     do n = 1, NS
        call random_number(xi); rn = r + 2.0_dp*(xi - 0.5_dp)               ! STEP (delta = 2)
        call random_number(xi(1))
        if (xi(1) < exp(-2*alpha*(norm2(rn) - norm2(r)))) r = rn          ! TEST and ACCEPT
        el = -alpha**2/2 + (alpha - 1)/norm2(r)                           ! local energy
        if (n > NEQ) then; ib = min(NB, 1 + (n - NEQ - 1)/bl); b(ib) = b(ib) + el/bl; end if
     end do
     m = sum(b)/NB                                                         ! AVERAGE (blocks)
     print '(a,f4.1,a,f8.4,a,f7.4,a,f8.4)', 'alpha=', alpha, '  E=', m, ' +- ', &
          sqrt(sum((b - m)**2)/(NB - 1)/NB), '   exact ', alpha**2/2 - alpha
  end do
end program
