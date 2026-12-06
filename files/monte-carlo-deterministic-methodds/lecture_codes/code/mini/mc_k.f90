! mc_k.f90 -- Monte Carlo k-eigenvalue of a bare slab.  Memory hook: FLY - HIT - CHOOSE - SCORE
program mc_k
  implicit none
  integer, parameter :: dp = kind(1d0), N = 4000, NIN = 20, NACT = 100
  real(dp), parameter :: nu = 2.70_dp, sf = 0.065280_dp, sc = 0.013056_dp, ss = 0.248064_dp
  real(dp), parameter :: st = sf + sc + ss, a = 2.872934_dp
  real(dp) :: bank(N), new(5*N), x, mu, r, k, score, s1, s2
  integer :: g, i, j, nn
  call random_seed()
  call random_number(bank); bank = a*(2*bank - 1); k = 1; s1 = 0; s2 = 0
  do g = 1, NIN + NACT
     nn = 0; score = 0
     do i = 1, N
        x = bank(i); mu = 2*u() - 1
        do
           x = x + mu*(-log(u())/st)                 ! FLY
           if (abs(x) > a) exit                       ! leaked
           score = score + nu*sf/st                   ! SCORE
           r = u()*st                                 ! HIT
           if (r < ss) then                           ! CHOOSE: scatter
              mu = 2*u() - 1; cycle
           end if
           if (r < ss + sf) then                      ! fission -> bank
              do j = 1, int(nu/k + u()); nn = nn + 1; new(nn) = x; end do
           end if
           exit
        end do
     end do
     k = score/N
     do i = 1, N; bank(i) = new(1 + int(u()*nn)); end do
     if (g > NIN) then; s1 = s1 + k; s2 = s2 + k*k; end if
  end do
  s1 = s1/NACT; s2 = s2/NACT
  print '(a,f8.5,a,f8.5,a)', 'k = ', s1, ' +- ', sqrt((s2 - s1**2)/NACT), '   (exact 1)'
contains
  real(dp) function u(); call random_number(u); end function
end program
