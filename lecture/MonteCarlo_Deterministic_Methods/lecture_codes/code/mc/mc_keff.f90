! mc_keff.f90 -- analog one-group Monte Carlo k-eigenvalue (power iteration)
! Same algorithm and random-number order as mc_keff.py (see that file).
! build:  gfortran -O2 -ffp-contract=off rng_mod.f90 mc_keff.f90 -o mc_keff
! run  :  ./mc_keff slab 2.256751 PUb 2000 50 250
program mc_keff
  use rng_mod
  implicit none
  real(dp) :: SIG_T, SIG_F, SIG_C, SIG_S
  character(len=8) :: mat
  real(dp), parameter :: PI = 3.141592653589793_dp
  integer, parameter :: NBINS = 20
  character(len=40) :: geom, arg
  real(dp) :: a, nu, p_s, p_f, kcp, k_prev, k_sum, k_gen, s, db, b, c, xi
  real(dp) :: mean, var, H, flux(NBINS), tot
  real(dp), allocatable :: bank(:,:), nbank(:,:), ks(:)
  real(dp) :: p(3), u(3), rr
  integer :: N, ni, na, nd, gen, i, j, nn, M, cnt(NBINS), maxbank
  logical :: done

  call getarg_d(1, geom)
  call getarg_d(2, arg); read(arg,*) a
  call getarg_d(3, mat)
  call set_material(mat, nu, SIG_F, SIG_C, SIG_S, SIG_T)
  call getarg_d(4, arg); read(arg,*) N
  call getarg_d(5, arg); read(arg,*) ni
  call getarg_d(6, arg); read(arg,*) na
  call rng_seed(1234567_i8)
  nd = 3; if (trim(geom) == 'slab') nd = 1
  p_s = SIG_S/SIG_T ; p_f = (SIG_S+SIG_F)/SIG_T ; kcp = nu*SIG_F/SIG_T
  maxbank = 6*N
  allocate(bank(3,N), nbank(3,maxbank), ks(ni+na))
  bank = 0.0_dp ; flux = 0.0_dp

  ! ---- initial source: uniform in the body ------------------------------
  do i = 1, N
     if (nd == 1) then
        bank(1,i) = a*(2.0_dp*rng() - 1.0_dp)
     else
        rr = a*rng()**(1.0_dp/3.0_dp)
        call iso_dir(u)
        bank(:,i) = rr*u
     end if
  end do

  k_prev = 1.0_dp
  do gen = 1, ni+na
     M = 0 ; k_sum = 0.0_dp
     do i = 1, N
        p = bank(:,i)
        call iso_dir(u)
        done = .false.
        do while (.not. done)
           s = -log(rng())/SIG_T
           if (nd == 1) then
              if (u(1) > 0.0_dp) then
                 db = (a - p(1))/u(1)
              else if (u(1) < 0.0_dp) then
                 db = (-a - p(1))/u(1)
              else
                 db = 1.0e30_dp
              end if
           else
              b = sum(p*u) ; c = sum(p*p) - a*a
              db = -b + sqrt(max(0.0_dp, b*b - c))
           end if
           if (s >= db) exit                          ! leakage
           p(1:nd) = p(1:nd) + s*u(1:nd)
           k_sum = k_sum + kcp                        ! collision estimator
           if (gen > ni) flux(bin_of(p)) = flux(bin_of(p)) + 1.0_dp/SIG_T
           xi = rng()
           if (xi < p_s) then                         ! scatter
              call iso_dir(u)
           else if (xi < p_f) then                    ! fission
              nn = int(nu/k_prev + rng())
              do j = 1, nn
                 M = M + 1
                 if (M > maxbank) stop 'bank overflow'
                 nbank(:,M) = p
              end do
              done = .true.
           else                                       ! capture
              done = .true.
           end if
        end do
     end do
     k_gen = k_sum/real(N,dp)
     cnt = 0
     do i = 1, N
        cnt(bin_of(bank(:,i))) = cnt(bin_of(bank(:,i))) + 1
     end do
     H = 0.0_dp
     do j = 1, NBINS
        if (cnt(j) > 0) H = H - (real(cnt(j),dp)/N)*log(real(cnt(j),dp)/N)/log(2.0_dp)
     end do
     ks(gen) = k_gen
     k_prev = k_gen
     do i = 1, N                                     ! renormalise bank to N
        bank(:,i) = nbank(:, int(rng()*M) + 1)
     end do
  end do

  mean = sum(ks(ni+1:))/na
  var  = sum((ks(ni+1:) - mean)**2)/(na - 1)
  write(*,'(a,a,f10.6,a,a)') trim(geom), '  size=', a, '  mat=', trim(mat)
  write(*,'(a,f10.6,a,f10.6)') 'k_eff = ', mean, ' +/- ', sqrt(var/na)
  write(*,'(a,5f10.6)') 'first gens k:', ks(1:5)
  tot = sum(flux)
  write(*,'(a,20f8.4)') 'flux shape:', flux/tot*NBINS
contains
  subroutine set_material(name, nu, sf, sc, ss, st)
    ! Sood, Forster & Parsons (2003), Tables 5 and 11 (one-group, cm^-1)
    character(len=*), intent(in) :: name
    real(dp), intent(out) :: nu, sf, sc, ss, st
    st = 0.32640_dp
    select case (trim(name))
    case ('PUa') ; nu = 3.24_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp
    case ('PUb') ; nu = 2.84_dp ; sf = 0.081600_dp ; sc = 0.019584_dp ; ss = 0.225216_dp
    case ('Ua')  ; nu = 2.70_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp
    case ('Ub')  ; nu = 2.797101_dp ; sf = 0.065280_dp ; sc = 0.013056_dp ; ss = 0.248064_dp
    case default ; stop 'unknown material'
    end select
  end subroutine set_material

  subroutine iso_dir(v)
    real(dp), intent(out) :: v(3)
    real(dp) :: mu, phi, st
    mu = 2.0_dp*rng() - 1.0_dp
    if (nd == 1) then
       v = (/ mu, 0.0_dp, 0.0_dp /)
    else
       phi = 2.0_dp*PI*rng()
       st = sqrt(max(0.0_dp, 1.0_dp - mu*mu))
       v = (/ st*cos(phi), st*sin(phi), mu /)
    end if
  end subroutine iso_dir

  integer function bin_of(q)
    real(dp), intent(in) :: q(3)
    if (nd == 1) then
       bin_of = min(NBINS, int((q(1)+a)/(2.0_dp*a)*NBINS) + 1)
    else
       bin_of = min(NBINS, int(sqrt(sum(q*q))/a*NBINS) + 1)
    end if
  end function bin_of

  subroutine getarg_d(i, a)
    ! i-th command-line argument; with no arguments the documented example is used
    integer, intent(in) :: i
    character(len=*), intent(out) :: a
    character(len=*), parameter :: DEFAULT_ARGS = 'slab 2.256751 PUb 2000 50 250'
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
end program mc_keff
