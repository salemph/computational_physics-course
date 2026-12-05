! mc_fixed.f90 -- fixed-source MC beam transmission through a slab
! Same algorithm and random-number order as mc_fixed.py.
! build: gfortran -O2 -ffp-contract=off rng_mod.f90 mc_fixed.f90 -o mc_fixed
! run  : ./mc_fixed 2.0 0.9 100000 analog
program mc_fixed
  use rng_mod
  implicit none
  real(dp), parameter :: W_LOW = 0.1_dp, W_SURV = 0.5_dp
  character(len=40) :: arg, mode
  real(dp) :: T, c, x, xn, mu, w, s, tr, rf, s1t, s2t, s1r, s2r, mt, mr, st, sr
  integer :: N, h

  call get_command_argument(1, arg); read(arg,*) T
  call get_command_argument(2, arg); read(arg,*) c
  call get_command_argument(3, arg); read(arg,*) N
  mode = 'analog'
  if (command_argument_count() > 3) call get_command_argument(4, mode)
  call rng_seed(987654321_i8)
  s1t = 0; s2t = 0; s1r = 0; s2r = 0

  do h = 1, N
     x = 0.0_dp ; mu = 1.0_dp ; w = 1.0_dp ; tr = 0.0_dp ; rf = 0.0_dp
     do
        s  = -log(rng())
        xn = x + s*mu
        if (xn >= T)   then ; tr = w ; exit ; end if
        if (xn <= 0.0_dp) then ; rf = w ; exit ; end if
        x = xn
        if (trim(mode) == 'analog') then
           if (rng() >= c) exit                     ! absorbed
        else
           w = w*c                                  ! survival biasing
           if (w < W_LOW) then                      ! Russian roulette
              if (rng() < w/W_SURV) then
                 w = W_SURV
              else
                 exit
              end if
           end if
        end if
        mu = 2.0_dp*rng() - 1.0_dp                  ! isotropic scattering
     end do
     s1t = s1t + tr ; s2t = s2t + tr*tr
     s1r = s1r + rf ; s2r = s2r + rf*rf
  end do
  mt = s1t/N ; mr = s1r/N
  st = sqrt(max(0.0_dp, (s2t/N - mt*mt)/(N-1)))
  sr = sqrt(max(0.0_dp, (s2r/N - mr*mr)/(N-1)))
  write(*,'(a,f6.3,a,f6.3,a,i9,2a)') 'T=', T, ' c=', c, ' N=', N, ' mode=', trim(mode)
  write(*,'(a,f10.6,a,f10.6)') 'transmission = ', mt, ' +/- ', st
  write(*,'(a,f10.6,a,f10.6)') 'reflection   = ', mr, ' +/- ', sr
  if (c == 0.0_dp) write(*,'(a,f10.6)') 'exact Tr     = ', exp(-T)
end program mc_fixed
