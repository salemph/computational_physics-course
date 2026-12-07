! resonance.f90 -- resonance absorption in an infinite H + U-238 mixture (Chapter 4)
! Same model and algorithms as resonance.py: SLBW resonance at 6.674 eV with psi-function
! Doppler broadening; Monte Carlo slowing down; deterministic marching solution of the
! slowing-down equation; NR and WR approximations.
! build: gfortran -O2 -ffp-contract=off ../mc/rng_mod.f90 resonance.f90 -o resonance
! run  : ./resonance 100 300 200000      (sigma_d [b], T [K], MC histories)
program resonance
  use rng_mod
  implicit none
  real(dp), parameter :: E0 = 6.674_dp, GN = 1.476e-3_dp, GG = 23.0e-3_dp, A = 238.0508_dp
  real(dp), parameter :: SIGP = 10.6_dp, KB = 8.617333e-5_dp, ES = 50.0_dp, EC = 4.0_dp
  real(dp), parameter :: PI = 3.141592653589793_dp
  integer, parameter :: NE = 25001
  real(dp) :: GAM, SIG0, ALPHA, du, sd, T, xi, pm, sm, pdet, pnr, pwr, Inr, Iwr
  real(dp) :: E(NE), sg(NE), sn(NE)
  character(len=40) :: arg
  integer :: N, i

  call getarg_d(1, arg); read(arg,*) sd
  call getarg_d(2, arg); read(arg,*) T
  call getarg_d(3, arg); read(arg,*) N
  GAM = GN + GG
  SIG0 = 2.6056e6_dp*((A + 1)/A)**2*(GN/GAM)/E0
  ALPHA = ((A - 1)/(A + 1))**2
  du = log(ES/EC)/(NE - 1)
  xi = -1.0_dp
  if (T > 0.0_dp) xi = GAM/sqrt(4.0_dp*E0*KB*T/A)
  do i = 1, NE                                   ! cross-section table
     E(i) = ES*exp(-du*(i - 1))
     sg(i) = SIG0*(GG/GAM)*sqrt(E0/E(i))*psi(2.0_dp*(E(i) - E0)/GAM, xi)
     sn(i) = SIG0*(GN/GAM)*psi(2.0_dp*(E(i) - E0)/GAM, xi)
  end do
  call p_mc(pm, sm)
  call p_det(pdet)
  call p_nr_wr(pnr, pwr, Inr, Iwr)
  write(*,'(a,f6.0,a,f6.0,a,f7.0,a,f8.5,a,f8.5,a,f8.5,a,f8.5,a,f8.5,a,f7.3,a)') 'sigma_d=', sd, &
       ' b T=', T, ' K  sigma0=', SIG0, ' b: p_MC = ', pm, ' +/- ', sm, '   p_det = ', pdet, &
       '   p_NR = ', pnr, '   p_WR = ', pwr, '   I_NR = ', Inr, ' b'
contains
  real(dp) function psi(x, xq)                   ! Doppler line shape (trapezoid, 4001 points)
    real(dp), intent(in) :: x, xq
    real(dp) :: W, y, dy, f, s
    integer :: k
    if (xq < 0.0_dp .or. abs(x) > 200.0_dp) then
       psi = 1.0_dp/(1.0_dp + x*x) ; return
    end if
    W = 12.0_dp/xq ; dy = 2.0_dp*W/4000.0_dp ; s = 0.0_dp
    do k = 0, 4000
       y = x - W + k*dy
       f = exp(-xq*xq*(x - y)**2/4.0_dp)/(1.0_dp + y*y)
       if (k == 0 .or. k == 4000) f = 0.5_dp*f
       s = s + f
    end do
    psi = xq/(2.0_dp*sqrt(PI))*s*dy
  end function psi

  real(dp) function interp(tab, En)
    real(dp), intent(in) :: tab(NE), En
    real(dp) :: tq, f
    integer :: j
    tq = log(ES/En)/du ; j = min(int(tq), NE - 2) ; f = tq - j
    interp = tab(j+1) + f*(tab(j+2) - tab(j+1))
  end function interp

  subroutine p_mc(p, s)
    real(dp), intent(out) :: p, s
    real(dp) :: En, g, su, st, x1
    integer :: h, esc
    call rng_seed(97531_i8)
    esc = 0
    do h = 1, N
       En = ES
       do
          g = interp(sg, En) ; su = SIGP + interp(sn, En) ; st = g + su + sd
          x1 = rng()
          if (x1 < g/st) exit                          ! captured
          if (x1 < (g + su)/st) then
             En = En*(ALPHA + (1.0_dp - ALPHA)*rng())  ! U-238 elastic
          else
             En = En*rng()                             ! hydrogen elastic
          end if
          if (En < EC) then ; esc = esc + 1 ; exit ; end if
       end do
    end do
    p = real(esc, dp)/N ; s = sqrt(p*(1.0_dp - p)/N)
  end subroutine p_mc

  subroutine p_det(p)
    real(dp), intent(out) :: p
    real(dp) :: su(NE), st(NE), cH(NE), cU(NE), cg(NE), gH(NE), gU(NE), F(NE), CHc(NE), CUc(NE)
    real(dp) :: w, S1, accH, accU, top, ff, CUtop, denom, Aabs, shift, a1, a2
    integer :: j, jj
    su = SIGP + sn ; st = sg + su + sd
    cH = sd/st ; cU = su/st ; cg = sg/st
    gH = 0 ; gU = 0 ; F = 0 ; CHc = 0 ; CUc = 0
    shift = log(1.0_dp/ALPHA)/du
    Aabs = cg(1)
    do j = 2, NE                                   ! march downwards in energy
       w = E(j-1) - E(j)
       S1 = cH(1)/ES
       if (E(j) >= ALPHA*ES) S1 = S1 + cU(1)/((1.0_dp - ALPHA)*ES)
       accH = CHc(j-1) + 0.5_dp*w*gH(j-1)
       top = (j - 1) - shift                       ! 0-based fractional index of E_j/alpha
       if (top <= 0.0_dp) then
          CUtop = 0.0_dp
       else
          jj = int(top) ; ff = top - jj
          if (jj + 1 < j - 1) then
             CUtop = CUc(jj+1) + ff*(CUc(jj+2) - CUc(jj+1))
          else
             CUtop = CUc(jj+1)
          end if
       end if
       accU = CUc(j-1) + 0.5_dp*w*gU(j-1) - CUtop
       denom = 1.0_dp - 0.5_dp*w*(cH(j) + cU(j)/(1.0_dp - ALPHA))/E(j)
       F(j) = (S1 + accH + accU/(1.0_dp - ALPHA))/denom
       gH(j) = cH(j)*F(j)/E(j) ; gU(j) = cU(j)*F(j)/E(j)
       CHc(j) = CHc(j-1) + 0.5_dp*w*(gH(j-1) + gH(j))
       CUc(j) = CUc(j-1) + 0.5_dp*w*(gU(j-1) + gU(j))
    end do
    do j = 2, NE
       a1 = cg(j-1)*F(j-1) ; a2 = cg(j)*F(j)
       Aabs = Aabs + 0.5_dp*(a1 + a2)*(E(j-1) - E(j))
    end do
    p = 1.0_dp - Aabs
  end subroutine p_det

  subroutine p_nr_wr(pn, pw, In, Iw)
    real(dp), intent(out) :: pn, pw, In, Iw
    real(dp) :: sb, xiU, fn(NE), fw(NE)
    sb = sd + SIGP
    xiU = 1.0_dp + ALPHA*log(ALPHA)/(1.0_dp - ALPHA)
    fn = sg*sb/(sg + sn + sb)
    fw = sg*sd/(sg + sd)
    In = sum(0.5_dp*(fn(2:) + fn(:NE-1)))*du
    Iw = sum(0.5_dp*(fw(2:) + fw(:NE-1)))*du
    pn = exp(-In/(sd + xiU*SIGP)) ; pw = exp(-Iw/sd)
  end subroutine p_nr_wr

  subroutine getarg_d(i, a)
    ! i-th command-line argument; with no arguments the documented example is used
    integer, intent(in) :: i
    character(len=*), intent(out) :: a
    character(len=*), parameter :: DEFAULT_ARGS = '100 300 200000'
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
end program resonance
