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

  call getarg_d(1, arg); read(arg,*) alpha
  call getarg_d(2, arg); read(arg,*) delta
  call getarg_d(3, arg); read(arg,*) ns
  call getarg_d(4, arg); read(arg,*) neq
  call getarg_d(5, arg); read(arg,*) nb
  call rng_seed(24680_i8)
  allocate(samples(ns), bm(nb))
  x = 0.5_dp; y = 0.5_dp; z = 0.5_dp
  rr = sqrt(x*x + y*y + z*z) ; acc = 0 ; n = 0
  do step = 0, neq + ns - 1
     xn = x + delta*(rng() - 0.5_dp)
     yn = y + delta*(rng() - 0.5_dp)
     zn = z + delta*(rng() - 0.5_dp)
     rn = sqrt(xn*xn + yn*yn + zn*zn)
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
  var  = sum((samples - mean)**2)/(n - 1)
  bs = n/nb
  do i = 1, nb
     bm(i) = sum(samples((i-1)*bs+1:i*bs))/bs
  end do
  bmean = sum(bm)/nb
  berr  = sqrt(sum((bm - bmean)**2)/(nb*(nb - 1)))
  naive = sqrt(var/n)
  write(*,'(a,f6.3,a,f6.3,a,i9)') 'alpha=', alpha, ' delta=', delta, ' steps=', ns
  write(*,'(a,f10.6,a,f10.6,a,f10.6)') 'E_var   = ', mean, ' +/- ', berr, &
       ' (blocking)   naive +/- ', naive
  write(*,'(a,f10.6,a,f10.6,a,f6.3)') 'exact   = ', alpha*alpha/2 - alpha, &
       '   Var(E_L) = ', var, '   acceptance = ', real(acc,dp)/ns

contains

  subroutine getarg_d(i, a)
    ! i-th command-line argument; with no arguments the documented example is used
    integer, intent(in) :: i
    character(len=*), intent(out) :: a
    character(len=*), parameter :: DEFAULT_ARGS = '0.9 1.0 200000 20000 50'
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
end program vmc_h
