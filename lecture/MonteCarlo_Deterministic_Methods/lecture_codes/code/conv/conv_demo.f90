! conv_demo.f90 -- convergence theory in practice (Chapter 6); same modes as conv_demo.py
!   coverage T c N R ref analog|implicit   confidence-interval coverage, VOV, zero scores
!   stability T mu                         explicit / implicit / diamond-difference streaming
! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 conv_demo.f90 -o conv_demo
program conv_demo
  use rng_mod
  implicit none
  character(len=40) :: mode, arg, gm   ! long enough for 4.539992976248485e-05
  real(dp) :: Tsl, c, ref, mu, f1, f2, rel, vov, z
  integer :: N, R

  call getarg_d(1, mode)
  if (trim(mode) == 'coverage') then
     call getarg_d(2, arg); read(arg,*) Tsl
     call getarg_d(3, arg); read(arg,*) c
     call getarg_d(4, arg); read(arg,*) N
     call getarg_d(5, arg); read(arg,*) R
     call getarg_d(6, arg); read(arg,*) ref
     call getarg_d(7, gm)
     call coverage(f1, f2, rel, vov, z)
     write(*,'(a,f4.1,a,f3.1,a,i0,a,i0,1x,a,a,f5.3,a,f5.3,a,f6.4,a,f6.4,a,f5.3)') 'T=', Tsl, ' c=', c, &
          ' N=', N, ' R=', R, trim(gm), ': P(|err|<1s) = ', f1, '  P(|err|<2s) = ', f2, &
          '  mean rel.err = ', rel, '  mean VOV = ', vov, '  zero-score replicas = ', z
  else
     call getarg_d(2, arg); read(arg,*) Tsl
     call getarg_d(3, arg); read(arg,*) mu
     call stability()
  end if
contains
  function mulmod48(a, b) result(p)
    integer(i8), intent(in) :: a, b
    integer(i8) :: p, a_hi, a_lo, b_hi, b_lo, mid
    a_hi = a/M24 ; a_lo = mod(a, M24) ; b_hi = b/M24 ; b_lo = mod(b, M24)
    mid = mod(a_hi*b_lo + a_lo*b_hi, M24)
    p = mod(a_lo*b_lo + mid*M24, M48)
  end function mulmod48

  function skip_ahead(x0, kin) result(xk)        ! independent streams (Chapter 3)
    integer(i8), intent(in) :: x0, kin
    integer(i8) :: xk, gk, base, kq
    gk = 1_i8 ; base = G ; kq = kin
    do while (kq > 0)
       if (mod(kq, 2_i8) == 1) gk = mulmod48(gk, base)
       base = mulmod48(base, base) ; kq = kq/2
    end do
    xk = mulmod48(gk, x0)
  end function skip_ahead

  subroutine coverage(p1, p2, mrel, mvov, pz)
    real(dp), intent(out) :: p1, p2, mrel, mvov, pz
    real(dp) :: sc(N), x, mu_, w, tr, m, d2, d4, sd, vv
    integer :: k, h, in1, in2, nz, nrel, nvov
    in1 = 0 ; in2 = 0 ; nz = 0 ; nrel = 0 ; nvov = 0 ; mrel = 0 ; mvov = 0
    do k = 0, R - 1
       state = skip_ahead(19073486328125_i8, int(k, i8)*1000000000_i8)
       do h = 1, N
          x = 0.0_dp ; mu_ = 1.0_dp ; w = 1.0_dp ; tr = 0.0_dp
          do
             x = x - log(rng())*mu_
             if (x >= Tsl) then ; tr = w ; exit ; end if
             if (x <= 0.0_dp) exit
             if (trim(gm) == 'analog') then
                if (rng() >= c) exit
             else
                w = w*c
                if (w < 0.1_dp) then
                   if (rng() < w/0.5_dp) then ; w = 0.5_dp ; else ; exit ; end if
                end if
             end if
             mu_ = 2.0_dp*rng() - 1.0_dp
          end do
          sc(h) = tr
       end do
       m = sum(sc)/N ; d2 = sum((sc - m)**2) ; d4 = sum((sc - m)**4)
       sd = sqrt(d2/N/(N - 1))
       if (sd == 0.0_dp) nz = nz + 1
       if (abs(m - ref) <= sd) in1 = in1 + 1
       if (abs(m - ref) <= 2.0_dp*sd) in2 = in2 + 1
       if (m > 0.0_dp) then ; mrel = mrel + sd/m ; nrel = nrel + 1 ; end if
       if (d2 > 0.0_dp) then ; vv = d4/d2**2 - 1.0_dp/N ; mvov = mvov + vv ; nvov = nvov + 1 ; end if
    end do
    p1 = real(in1, dp)/R ; p2 = real(in2, dp)/R ; pz = real(nz, dp)/R
    if (nrel > 0) mrel = mrel/nrel
    if (nvov > 0) mvov = mvov/nvov
  end subroutine coverage

  subroutine stability()
    real(dp) :: tau, rr
    integer :: nx, j
    write(*,'(a,f4.1,a,f4.2,a,es13.6)') 'T=', Tsl, ' mu=', mu, ': exact exit flux = ', exp(-Tsl/mu)
    write(*,'(a)') '   nx    tau      explicit Euler      implicit (step)     diamond difference'
    nx = 1
    do j = 1, 9
       tau = Tsl/nx ; rr = tau/mu
       write(*,'(2x,i4,2x,f7.4,3(2x,es13.6))') nx, tau, (1.0_dp - rr)**nx, (1.0_dp/(1.0_dp + rr))**nx, &
            ((1.0_dp - rr/2)/(1.0_dp + rr/2))**nx
       nx = 2*nx
    end do
  end subroutine stability

  subroutine getarg_d(i, a)
    ! i-th command-line argument; with no arguments the documented example is used
    integer, intent(in) :: i
    character(len=*), intent(out) :: a
    character(len=*), parameter :: DEFAULT_ARGS = 'coverage 2.0 0.0 1000 1000 0.1353352832366127 analog'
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
end program conv_demo
