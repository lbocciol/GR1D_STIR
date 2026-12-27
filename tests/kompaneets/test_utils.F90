! helpers shared by the Kompaneets tests
module test_utils
  use kompaneets_kernels
  implicit none
  real*8, parameter :: clight = 2.99792458d10, mev_erg = 1.60217733d-6
  ! setup of Section III of the paper: G^2 = 1.55d-33, n = rho/(939 MeV)
  real*8, parameter :: sigma0_paper = 2.0d0*1.55d-33/(3.0d0*kom_pi*clight)
  integer, parameter :: ng12 = 12
  real*8, parameter :: bot12(ng12) = (/0.0d0,2.0d0,4.0d0,6.99319761d0,11.47281358d0,18.17700149d0, &
       28.2104811d0,43.22657471d0,65.69964247d0,99.33280883d0,149.66816543d0,225.0d0/)
  real*8, parameter :: top12(ng12) = (/2.0d0,4.0d0,6.99319761d0,11.47281358d0,18.17700149d0, &
       28.2104811d0,43.22657471d0,65.69964247d0,99.33280883d0,149.66816543d0,225.0d0,337.74153363d0/)
  integer :: nfailed = 0
contains
  subroutine check(name, val, tol)     ! passes if |val| <= tol (NaN fails)
    character(*), intent(in) :: name
    real*8, intent(in) :: val, tol
    logical :: ok
    ok = abs(val).le.tol
    if (.not.ok) nfailed = nfailed+1
    write(*,'(a5,a,t72,1p,e10.2,a,e9.2,a)') merge("ok   ","FAIL ",ok), name, val, " (max", tol, ")"
  end subroutine check
  subroutine check_true(name, ok)
    character(*), intent(in) :: name
    logical, intent(in) :: ok
    if (.not.ok) nfailed = nfailed+1
    write(*,'(a5,a)') merge("ok   ","FAIL ",ok), name
  end subroutine check_true
  subroutine finish()
    if (nfailed.gt.0) then
       write(*,*) nfailed, "checks failed"
       stop 1
    endif
    write(*,*) "all checks passed"
  end subroutine finish
  subroutine seed_rng()
    integer :: n
    integer, allocatable :: s(:)
    call random_seed(size=n)
    allocate(s(n))
    s = 20261227
    call random_seed(put=s)
  end subroutine seed_rng
  real*8 function rnd(a, b)
    real*8, intent(in) :: a, b
    call random_number(rnd)
    rnd = a+(b-a)*rnd
  end function rnd
  real*8 function rndlog(a, b)
    real*8, intent(in) :: a, b
    rndlog = exp(rnd(log(a),log(b)))
  end function rndlog
  pure real*8 function fermi(x)
    real*8, intent(in) :: x
    if (x.gt.0.0d0) then
       fermi = exp(-min(x,690.0d0))/(1.0d0+exp(-min(x,690.0d0)))
    else
       fermi = 1.0d0/(1.0d0+exp(max(x,-690.0d0)))
    endif
  end function fermi
  subroutine grid12(w, h, eint, theta, ecen)
    real*8, intent(out) :: w(ng12), h(ng12-1), eint(ng12-1), theta(ng12-1), ecen(ng12)
    ecen = 0.5d0*(bot12+top12)
    call kom_grid(ng12,bot12,top12,ecen,w,h,eint,theta)
  end subroutine grid12
  ! random spectrum: mixture of diluted Fermi-Dirac spectra, optionally with noise in ln f
  subroutine random_spectrum(ecen, f)
    real*8, intent(in) :: ecen(:)
    real*8, intent(out) :: f(:)
    real*8 :: T1, T2, e1, e2, d, amp
    integer :: j
    T1 = rndlog(0.5d0,60.0d0); T2 = rndlog(0.5d0,60.0d0)
    e1 = rnd(-10.0d0,20.0d0);  e2 = rnd(-10.0d0,20.0d0)
    d = rnd(0.0d0,1.0d0); amp = 0.0d0
    if (rnd(0.0d0,1.0d0).lt.0.3d0) amp = 10.0d0
    if (rnd(0.0d0,1.0d0).lt.0.1d0) amp = 200.0d0
    do j=1,size(f)
       f(j) = d*fermi(ecen(j)/T1-e1)+(1.0d0-d)*fermi(ecen(j)/T2-e2)
       f(j) = max(1.0d-90,f(j)*exp(-amp*rnd(0.0d0,1.0d0)))
    enddo
  end subroutine random_spectrum
  ! random zone: Gamma/c, neutron share, axial response
  subroutine random_zone(eint, T, rho, Gam, wn, SA)
    real*8, intent(in) :: eint(:)
    real*8, intent(out) :: T, rho, Gam(:), wn(:), SA
    real*8 :: ye, x, nn, np
    T = rndlog(0.5d0,60.0d0); rho = rndlog(1.0d9,1.0d15); ye = rnd(0.01d0,0.6d0); x = rnd(0.0d0,1.0d0)
    call kom_nucleons(rho,T,ye,x*(1.0d0-ye),x*ye,int(rnd(0.0d0,2.0d0)),nn,np,SA)
    call kom_gamma(size(eint)+1,eint,T,nn,np,SA,kom_sigma0,int(rnd(0.0d0,3.0d0)),Gam,wn)
  end subroutine random_zone
  ! angular factor that a real distribution can have: occupation <= 1 in every direction limits |H|/J to
  ! 1-f, and scattering during the step (optical depth tau) limits it to about 1/(1+tau)
  subroutine physical_blocking(ecen, eint, f, Gam, wn, SA, dt, bedge)
    real*8, intent(in) :: ecen(:), eint(:), f(:), Gam(:), wn(:), SA, dt
    real*8, intent(out) :: bedge(:)
    real*8 :: hf(size(f)), chi(size(f)), tau, c
    integer :: j, m
    c = rnd(0.0d0,1.0d0)
    if (rnd(0.0d0,1.0d0).lt.0.3d0) c = 0.0d0
    do j=1,size(f)
       m = min(j,size(eint))
       tau = dt*Gam(m)*kom_mnuc/eint(m)**6*ecen(j)**2
       hf(j) = c*(1.0d0-min(1.0d0,f(j)))/(1.0d0+tau)
       chi(j) = 1.0d0/3.0d0+2.0d0/3.0d0*hf(j)**2
    enddo
    call kom_blocking(size(f),f,hf,chi,SA,wn,bedge)
  end subroutine physical_blocking
end module test_utils
