! rng_mod.f90 -- portable 48-bit multiplicative congruential generator
!   x_{n+1} = g*x_n mod 2^48 , g = 5^19 ; xi = x/2^48
! Integer products are split into 24-bit halves so every intermediate
! value is < 2^48 and fits a 64-bit signed integer: bit-identical to rng.py.
module rng_mod
  implicit none
  integer, parameter :: i8 = selected_int_kind(18)
  integer, parameter :: dp = kind(1.0d0)
  integer(i8), parameter :: G    = 19073486328125_i8        ! 5**19
  integer(i8), parameter :: M24  = 16777216_i8              ! 2**24
  integer(i8), parameter :: M48  = 281474976710656_i8       ! 2**48
  integer(i8), parameter :: G_HI = G / M24, G_LO = mod(G, M24)
  integer(i8), save :: state = 19073486328125_i8
contains
  subroutine rng_seed(s)
    integer(i8), intent(in) :: s
    state = mod(s, M48)
    if (mod(state, 2_i8) == 0) state = state + 1
  end subroutine rng_seed

  function rng() result(xi)
    real(dp) :: xi
    integer(i8) :: x_hi, x_lo, mid
    x_hi = state / M24
    x_lo = mod(state, M24)
    mid   = mod(x_hi*G_LO + x_lo*G_HI, M24)
    state = mod(x_lo*G_LO + mid*M24, M48)
    xi = real(state, dp) / real(M48, dp)
  end function rng
end module rng_mod
