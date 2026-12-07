! rec_demo.f90 -- recurrence relations in Monte Carlo and deterministic transport (Chapter 3)
! Same four modes and algorithms as rec_demo.py (legendre, expint, skip, neumann).
! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 rec_demo.f90 -o rec_demo
! run  : ./rec_demo neumann 2.0 0.9 200000 200
program rec_demo
  use rng_mod
  implicit none
  character(len=40) :: mode, arg
  real(dp) :: x, t, s, ex, Tsl, c, sd
  real(dp), allocatable :: P(:), Ef(:), Eb(:), Tm(:), Td(:)
  integer :: lmax, nmax, l, n, i, Nh, R
  integer(i8) :: k, xs, kk
  integer, parameter :: show(9) = (/1, 2, 3, 5, 10, 15, 20, 25, 30/)

  call getarg_d(1, mode)
  select case (trim(mode))
  case ('legendre')
     call getarg_d(2, arg); read(arg,*) x
     call getarg_d(3, arg); read(arg,*) t
     call getarg_d(4, arg); read(arg,*) lmax
     allocate(P(0:lmax))
     P(0) = 1.0_dp ; P(1) = x
     do l = 1, lmax - 1                          ! DLMF 18.9.1
        P(l+1) = ((2*l + 1)*x*P(l) - l*P(l-1))/(l + 1)
     end do
     s = 0.0_dp
     do l = 0, lmax
        s = s + P(l)*t**l
     end do
     ex = 1.0_dp/sqrt(1.0_dp - 2.0_dp*x*t + t*t)  ! generating function, DLMF 18.12.11
     write(*,'(a,f4.2,a,f4.2,a,i0,a,f18.15,a,f18.15,a,es9.2,a,i0,a,es22.15)') 'x=', x, ' t=', t, &
          ' lmax=', lmax, ': sum P_l t^l = ', s, '  generating fn = ', ex, '  diff = ', s - ex, &
          '   P_', lmax, ' = ', P(lmax)
  case ('expint')
     call getarg_d(2, arg); read(arg,*) x
     call getarg_d(3, arg); read(arg,*) nmax
     allocate(Ef(nmax), Eb(nmax))
     call expint_forward(x, nmax, Ef)
     Eb(nmax) = Ef(nmax)*(1.0_dp + 1.0e-10_dp)   ! start perturbed by 1e-10
     do n = nmax - 1, 1, -1
        Eb(n) = (exp(-x) - n*Eb(n+1))/x
     end do
     write(*,'(a,f5.1,a)') 'x = ', x, &
          ':  n   E_n forward            E_n backward (start error 1e-10)   rel. diff'
     do i = 1, 9
        n = show(i)
        if (n <= nmax) write(*,'(6x,i3,2x,es22.15,2x,es23.15,2x,es9.2)') n, Ef(n), Eb(n), &
             abs(Eb(n) - Ef(n))/Ef(n)
     end do
  case ('skip')
     call getarg_d(2, arg); read(arg,*) k
     xs = 19073486328125_i8
     do kk = 1, k
        xs = mulmod48(G, xs)
     end do
     write(*,'(a,i0,a,i0,a,i0,a,i0)') 'k=', k, ': stepping -> ', xs, '   skip-ahead -> ', &
          skip_ahead(19073486328125_i8, k), '   jump 10^12 -> ', &
          skip_ahead(19073486328125_i8, 1000000000000_i8)
  case ('neumann')
     call getarg_d(2, arg); read(arg,*) Tsl
     call getarg_d(3, arg); read(arg,*) c
     call getarg_d(4, arg); read(arg,*) Nh
     call getarg_d(5, arg); read(arg,*) R
     nmax = 10
     allocate(Tm(0:nmax), Td(0:nmax))
     call cp_neumann(Tsl, c, R, nmax, Td)
     call mc_neumann(Tsl, c, Nh, nmax, Tm)
     write(*,'(a,f4.1,a,f4.2,a,i0,a)') 'T=', Tsl, ' c=', c, &
          ': n   T_n (Monte Carlo)   +/-        T_n (CP recurrence, ', R, ' regions)'
     do n = 0, nmax
        sd = sqrt(Tm(n)*(1.0_dp - Tm(n))/Nh)
        write(*,'(11x,i2,2x,f8.6,6x,f8.6,3x,f8.6)') n, Tm(n), sd, Td(n)
     end do
     write(*,'(a,f8.6,17x,f8.6)') '     sum   ', sum(Tm), sum(Td)
  end select
contains
  function mulmod48(a, b) result(p)               ! (a*b) mod 2^48, 24-bit split
    integer(i8), intent(in) :: a, b
    integer(i8) :: p, a_hi, a_lo, b_hi, b_lo, mid
    a_hi = a/M24 ; a_lo = mod(a, M24) ; b_hi = b/M24 ; b_lo = mod(b, M24)
    mid = mod(a_hi*b_lo + a_lo*b_hi, M24)
    p = mod(a_lo*b_lo + mid*M24, M48)
  end function mulmod48

  function skip_ahead(x0, kin) result(xk)         ! g^k by square-and-multiply
    integer(i8), intent(in) :: x0, kin
    integer(i8) :: xk, gk, base, kq
    gk = 1_i8 ; base = G ; kq = kin
    do while (kq > 0)
       if (mod(kq, 2_i8) == 1) gk = mulmod48(gk, base)
       base = mulmod48(base, base)
       kq = kq/2
    end do
    xk = mulmod48(gk, x0)
  end function skip_ahead

  real(dp) function expint_E1(z)                  ! series (z<=1) / continued fraction
    real(dp), intent(in) :: z
    real(dp) :: ssum, term, dd, b, cc, d, h, an, de
    integer :: j
    if (z <= 1.0_dp) then
       ssum = 0.0_dp ; term = 1.0_dp ; j = 0
       do
          j = j + 1
          term = -term*z/j
          dd = -term/j
          ssum = ssum + dd
          if (abs(dd) < 1.0e-17_dp*abs(ssum)) exit
       end do
       expint_E1 = -0.5772156649015329_dp - log(z) + ssum
    else
       b = z + 1.0_dp ; cc = 1.0e300_dp ; d = 1.0_dp/b ; h = d
       do j = 1, 499
          an = -real(j*j, dp)
          b = b + 2.0_dp
          d = 1.0_dp/(an*d + b)
          cc = b + an/cc
          de = cc*d
          h = h*de
          if (abs(de - 1.0_dp) < 1.0e-16_dp) exit
       end do
       expint_E1 = h*exp(-z)
    end if
  end function expint_E1

  subroutine expint_forward(z, nm, E)             ! DLMF 8.19.12, forward
    real(dp), intent(in) :: z
    integer, intent(in) :: nm
    real(dp), intent(out) :: E(nm)
    integer :: j
    E(1) = expint_E1(z)
    do j = 1, nm - 1
       E(j+1) = (exp(-z) - z*E(j))/j
    end do
  end subroutine expint_forward

  real(dp) function E3(z)
    real(dp), intent(in) :: z
    real(dp) :: E(3)
    if (z == 0.0_dp) then
       E3 = 0.5_dp
    else
       call expint_forward(z, 3, E) ; E3 = E(3)
    end if
  end function E3

  subroutine cp_neumann(TT, cs, RR, nm, Tn)
    real(dp), intent(in) :: TT, cs
    integer, intent(in) :: RR, nm
    real(dp), intent(out) :: Tn(0:nm)
    real(dp) :: h, f(RR), e(RR), PR(RR), Pd(0:RR-1), tt0
    integer :: ii, jj, nn, dd
    h = TT/RR
    do ii = 1, RR
       f(ii) = exp(-(ii-1)*h) - exp(-ii*h)
       PR(ii) = (E3((RR - ii)*h) - E3((RR - ii + 1)*h))/(2.0_dp*h)
    end do
    Pd(0) = 1.0_dp - (0.5_dp - E3(h))/h
    do dd = 1, RR - 1
       tt0 = (dd - 1)*h
       Pd(dd) = (E3(tt0) - 2.0_dp*E3(tt0 + h) + E3(tt0 + 2.0_dp*h))/(2.0_dp*h)
    end do
    Tn(0) = exp(-TT)
    do nn = 1, nm
       e = cs*f
       Tn(nn) = sum(e*PR)
       do jj = 1, RR
          f(jj) = 0.0_dp
          do ii = 1, RR
             f(jj) = f(jj) + e(ii)*Pd(abs(ii - jj))
          end do
       end do
    end do
  end subroutine cp_neumann

  subroutine mc_neumann(TT, cs, NN, nm, Tn)
    real(dp), intent(in) :: TT, cs
    integer, intent(in) :: NN, nm
    real(dp), intent(out) :: Tn(0:nm)
    real(dp) :: xx, mu
    integer :: hh, nc
    call rng_seed(13579_i8)
    Tn = 0.0_dp
    do hh = 1, NN
       xx = 0.0_dp ; mu = 1.0_dp ; nc = 0
       do
          xx = xx - log(rng())*mu
          if (xx >= TT) then
             if (nc <= nm) Tn(nc) = Tn(nc) + 1.0_dp
             exit
          end if
          if (xx <= 0.0_dp) exit
          if (rng() >= cs) exit
          nc = nc + 1
          mu = 2.0_dp*rng() - 1.0_dp
       end do
    end do
    Tn = Tn/NN
  end subroutine mc_neumann

  subroutine getarg_d(i, a)
    ! i-th command-line argument; with no arguments the documented example is used
    integer, intent(in) :: i
    character(len=*), intent(out) :: a
    character(len=*), parameter :: DEFAULT_ARGS = 'neumann 2.0 0.9 200000 200'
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
end program rec_demo
