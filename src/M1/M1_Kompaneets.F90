!-*-f90-*-
! Inelastic neutrino-nucleon scattering in the Kompaneets approximation,
! Wang & Burrows 2020 (PRD 102, 023017). Equation numbers refer to that paper;
! tests/kompaneets/PLAN.md has the derivation of everything that differs from it.
!
!   df/dt = eps^-2 d/deps { Gamma [T df/deps + f - b f^2] }
!   Gamma = c (eps^4/m) sum_N kappa_N R_N
!
! kompaneets_kernels has no GR1D dependencies: with -DKOMPANEETS_STANDALONE this
! file compiles alone (tests/kompaneets). Energies and temperatures are in MeV,
! opacities in cm^-1. The driver M1_Kompaneets is at the end of the file.

module kompaneets_kernels

  implicit none

  real*8, parameter :: kom_pi = 3.14159265358979d0
  real*8, parameter :: kom_hbarc = 1.97326966d-11       ! MeV cm
  real*8, parameter :: kom_amu_cgs = 1.66053873d-24     ! g
  real*8, parameter :: kom_amu_mev = 931.49432d0        ! MeV
  real*8, parameter :: kom_mnuc = 939.0d0               ! nucleon mass [MeV]
  real*8, parameter :: kom_gfermi = 1.16637d-11         ! MeV^-2
  real*8, parameter :: kom_sin2thw = 0.23129d0
  real*8, parameter :: kom_ga = 1.2723d0

  ! 2 G_F^2 (hbar c)^2/(3 pi) = 1.124d-44 cm^2 MeV^-2
  real*8, parameter :: kom_sigma0 = 2.0d0*(kom_gfermi*kom_hbarc)**2/(3.0d0*kom_pi)

  ! correction for higher orders in eps/m: 0 none, 1 the paper's 1-lambda
  ! (floored at 0), 2 a form equal to it at first order that is always positive
  integer, parameter :: kom_icorr_default = 2

  real*8, parameter :: kom_fmin = 1.0d-90               ! limits of f where logs are taken
  real*8, parameter :: kom_fmax = 1.0d0 - 1.0d-12
  real*8, parameter :: kom_tol = 1.0d-9                 ! Newton: relative change of f
  ! f may exceed max(1, largest input) by this factor: not tighter than the solver tolerance
  real*8, parameter :: kom_fcap = 1.0d0 + 1.0d-9
  integer, parameter :: kom_maxiter = 30
  integer, parameter :: kom_maxhalvings = 6             ! at most 2^6 sub-steps
  ! groups are not emptied below this part of the largest group: less than rounding for number and energy,
  ! but M1_implicitstep can fail when neighbouring groups at the top differ by 10 orders of magnitude
  real*8, parameter :: kom_empty = 1.0d-18

contains

  subroutine kom_nucleons(rho, T, ye, xn, xp, isupp, nn, np, SA)

    ! number densities of free nucleons [cm^-3] and axial response factor.
    ! isupp = 1: as in the NuLib opacities, nucleon final-state blocking (in the
    ! number densities) and many-body axial suppression SA. isupp = 0: SA = 1.

    real*8, intent(in) :: rho, T, ye, xn, xp            ! g cm^-3, MeV
    integer, intent(in) :: isupp
    real*8, intent(out) :: nn, np, SA
    real*8 :: nb, A, B, C

    nn = rho*max(xn,0.0d0)/kom_amu_cgs
    np = rho*max(xp,0.0d0)/kom_amu_cgs
    SA = 1.0d0

    if (isupp.eq.1) then
       nn = nn*blocking(nn)
       np = np*blocking(np)
       nb = rho/kom_amu_cgs*1.0d-39                     ! fm^-3
       A = 920.0d0*nb*(1.0d0-ye+ye**2)/T**1.22d0
       B = 3.05d0/T**0.75d0
       C = 6140.0d0*nb*ye*(1.0d0-ye)/sqrt(T) + 1.5d13*nb**4/T**6
       SA = 1.0d0/(1.0d0+A*(1.0d0+B*exp(-min(C,700.0d0))))
    endif

  contains

    real*8 function blocking(n)
      ! xi/sqrt(1+xi^2) with xi = 3T/(2 E_F), written with 1/xi so that n = 0 works
      real*8, intent(in) :: n
      real*8 :: EF
      EF = kom_hbarc**2/(2.0d0*kom_amu_mev)*(3.0d0*kom_pi**2*n)**(2.0d0/3.0d0)
      blocking = 1.0d0/sqrt(1.0d0+(2.0d0*EF/(3.0d0*T))**2)
    end function blocking

  end subroutine kom_nucleons

  subroutine kom_couplings(iN, SA, c1, dN, a, b, aH, aK)

    ! iN = 1 neutrons, 2 protons
    integer, intent(in) :: iN
    real*8, intent(in) :: SA
    real*8, intent(out) :: c1       ! V^2 + 5 A^2, Eq. (17)
    real*8, intent(out) :: dN       ! delta_N, Eq. (18)
    real*8, intent(out) :: a, b     ! lambda = a eps/m - b T/m, Eq. (45)
    real*8, intent(out) :: aH, aK   ! weights of h^2 and k^2, Eq. (46); aH+aK = 1
    real*8 :: V2, A2

    if (iN.eq.1) then
       V2 = 0.25d0
    else
       V2 = (0.5d0-2.0d0*kom_sin2thw)**2
    endif
    A2 = SA*(0.5d0*kom_ga)**2

    c1 = V2 + 5.0d0*A2
    dN = (V2-A2)/(V2+3.0d0*A2)
    a = 8.0d0*(2.0d0-dN)/(3.0d0-dN)
    b = (50.0d0-22.0d0*dN)/(3.0d0-dN)
    aH = 3.0d0*(1.0d0-dN)/(3.0d0-dN)
    aK = 2.0d0*dN/(3.0d0-dN)

  end subroutine kom_couplings

  subroutine kom_grid(ng, ebot, etop, ecen, w, h, eint, theta)

    ! w(j) f(j) is the number in group j; edge j is between groups j and j+1

    integer, intent(in) :: ng
    real*8, intent(in) :: ebot(ng), etop(ng), ecen(ng)
    real*8, intent(out) :: w(ng)
    real*8, intent(out) :: h(ng-1)       ! distance of the group centres
    real*8, intent(out) :: eint(ng-1)    ! energy of the edge
    real*8, intent(out) :: theta(ng-1)   ! position of the edge between the centres, 0 to 1
    integer :: j

    do j=1,ng
       w(j) = ecen(j)**2*(etop(j)-ebot(j))
    enddo
    do j=1,ng-1
       h(j) = ecen(j+1)-ecen(j)
       eint(j) = etop(j)
       theta(j) = (eint(j)-ecen(j))/h(j)
    enddo

  end subroutine kom_grid

  subroutine kom_gamma(ng, eint, T, nn, np, SA, sigma0, icorr, Gam, wn)

    integer, intent(in) :: ng, icorr
    real*8, intent(in) :: eint(ng-1), T, nn, np, SA, sigma0
    real*8, intent(out) :: Gam(ng-1)     ! Gamma/c [MeV^3 cm^-1]
    real*8, intent(out) :: wn(ng-1)      ! share of the neutrons in it
    real*8 :: c1(2), a(2), b(2), dN, aH, aK, dens(2), G(2), R
    integer :: iN, j

    dens(1) = nn
    dens(2) = np
    do iN=1,2
       call kom_couplings(iN,SA,c1(iN),dN,a(iN),b(iN),aH,aK)
    enddo

    do j=1,ng-1
       do iN=1,2
          if (icorr.eq.0) then
             R = 1.0d0
          else if (icorr.eq.1) then
             R = max(0.0d0, 1.0d0-(a(iN)*eint(j)-b(iN)*T)/kom_mnuc)
          else
             R = (1.0d0+b(iN)*T/kom_mnuc)/(1.0d0+0.5d0*a(iN)*eint(j)/kom_mnuc)**2
          endif
          G(iN) = eint(j)**6/kom_mnuc*sigma0*c1(iN)*dens(iN)*R
       enddo
       Gam(j) = G(1)+G(2)
       if (Gam(j).gt.0.0d0) then
          wn(j) = G(1)/Gam(j)
       else
          wn(j) = 1.0d0
       endif
    enddo

  end subroutine kom_gamma

  subroutine kom_blocking(ng, f, hflux, chi, SA, wn, bedge)

    ! angular factor b of the blocking term: <f f'> = b f^2. 1 for an isotropic
    ! distribution, 0 for a beam. Occupation <= 1 in every direction limits the
    ! flux factor to 1-f; without this limit b < 1 allows a stationary f up to 1/b

    integer, intent(in) :: ng
    real*8, intent(in) :: f(ng)
    real*8, intent(in) :: hflux(ng)      ! |H|/J
    real*8, intent(in) :: chi(ng)        ! Eddington factor
    real*8, intent(in) :: SA, wn(ng-1)
    real*8, intent(out) :: bedge(ng-1)
    real*8 :: c1, dN, a, b, aHn, aKn, aHp, aKp, hh, kk, hl(ng)
    integer :: j

    call kom_couplings(1,SA,c1,dN,a,b,aHn,aKn)
    call kom_couplings(2,SA,c1,dN,a,b,aHp,aKp)

    do j=1,ng
       hl(j) = min(hflux(j),max(0.0d0,1.0d0-f(j)))
    enddo
    do j=1,ng-1
       hh = hl(j)*hl(j+1)
       kk = 0.25d0*(3.0d0*chi(j)-1.0d0)*(3.0d0*chi(j+1)-1.0d0)
       bedge(j) = 1.0d0 - (wn(j)*aHn+(1.0d0-wn(j))*aHp)*hh &
            - (wn(j)*aKn+(1.0d0-wn(j))*aKp)*kk
       bedge(j) = min(1.0d0,max(0.0d0,bedge(j)))
    enddo

  end subroutine kom_blocking

  pure real*8 function kom_log1pexp(x)
    ! log(1+exp(x)) without overflow
    real*8, intent(in) :: x
    if (x.gt.0.0d0) then
       kom_log1pexp = x + log(1.0d0+exp(-min(x,700.0d0)))
    else
       kom_log1pexp = log(1.0d0+exp(max(x,-700.0d0)))
    endif
  end function kom_log1pexp

  subroutine kom_edge_rates(ng, h, theta, f, T, Gam, ghat, ez)

    ! rate at each edge such that the flux of kom_flux is the exact one for
    ! ln[f/(1-f)] linear in energy between the two group centres

    integer, intent(in) :: ng
    real*8, intent(in) :: h(ng-1), theta(ng-1), f(ng), T, Gam(ng-1)
    real*8, intent(out) :: ghat(ng-1)
    real*8, intent(out) :: ez(ng-1)      ! exp(-h/T)
    real*8 :: psi(ng), lim, z, d, psiL, psiR, psiI, Y, By, lfac
    integer :: j

    do j=1,ng
       lim = min(kom_fmax,max(kom_fmin,f(j)))
       psi(j) = log(lim)-log(1.0d0-lim)
    enddo

    do j=1,ng-1
       z = h(j)/T
       ez(j) = exp(-min(z,700.0d0))

       ! limited slope, anchored on the fuller side
       d = min(5.0d0,max(-8.0d0,psi(j+1)-psi(j)))
       if (f(j).ge.f(j+1)) then
          psiL = psi(j)
       else
          psiL = psi(j+1)-d
       endif
       psiR = psiL+d
       psiI = psiL+theta(j)*d

       Y = d+z
       if (abs(Y).lt.1.0d-5) then
          By = 1.0d0+0.5d0*Y
       else if (Y.lt.-700.0d0) then
          By = 0.0d0
       else
          By = Y/(1.0d0-exp(-Y))
       endif

       ! f_I (1-f_I)/[f_R (1-f_L)] with ln f = -ln(1+e^-psi), ln(1-f) = -ln(1+e^psi)
       lfac = kom_log1pexp(-psiR)+kom_log1pexp(psiL)-kom_log1pexp(-psiI)-kom_log1pexp(psiI)

       ! Gam stays outside of the exponential: it can be 0
       ghat(j) = Gam(j)/z*By*exp(lfac)
    enddo

  end subroutine kom_edge_rates

  subroutine kom_flux(ng, f, ghat, ez, bedge, Flx)

    ! w_j df_j/dt = Flx_j - Flx_{j-1}: positive towards lower energies

    integer, intent(in) :: ng
    real*8, intent(in) :: f(ng), ghat(ng-1), ez(ng-1), bedge(ng-1)
    real*8, intent(out) :: Flx(ng-1)
    integer :: j

    do j=1,ng-1
       Flx(j) = ghat(j)*(f(j+1)*(1.0d0-bedge(j)*f(j)) - ez(j)*f(j)*(1.0d0-bedge(j)*f(j+1)))
    enddo

  end subroutine kom_flux

  subroutine kom_tridiag(n, w, a, u, rhs, x)

    ! (w_j+a_j+u_{j-1}) x_j - u_j x_{j+1} - a_{j-1} x_{j-1} = rhs_j
    ! with w > 0, a >= 0, u >= 0: elimination without a subtraction

    integer, intent(in) :: n
    real*8, intent(in) :: w(n), a(n-1), u(n-1), rhs(n)
    real*8, intent(out) :: x(n)
    real*8 :: what, p(n), r(n)
    integer :: j

    what = w(1)
    r(1) = rhs(1)
    do j=1,n-1
       p(j) = what+a(j)
       r(j+1) = rhs(j+1)+a(j)*(r(j)/p(j))
       what = w(j+1)+u(j)*(what/p(j))
    enddo
    x(n) = r(n)/what
    do j=n-1,1,-1
       x(j) = (r(j)+u(j)*x(j+1))/p(j)
    enddo

  end subroutine kom_tridiag

  subroutine kom_step(ng, w, h, theta, f0, T, Gam, bedge, dtau, fcap, f, niter, ok)

    ! one backward Euler step: Newton, then one sweep with only positive terms

    integer, intent(in) :: ng
    real*8, intent(in) :: w(ng), h(ng-1), theta(ng-1), f0(ng), T, Gam(ng-1), bedge(ng-1)
    real*8, intent(in) :: dtau, fcap
    real*8, intent(out) :: f(ng)
    integer, intent(out) :: niter
    logical, intent(out) :: ok
    real*8 :: ghat(ng-1), ez(ng-1), g(ng-1), bc(ng-1), u(ng-1), a(ng-1), q(ng-1)
    real*8 :: rhs(ng), fnew(ng), change
    integer :: j

    call kom_edge_rates(ng,h,theta,f0,T,Gam,ghat,ez)
    do j=1,ng-1
       g(j) = dtau*ghat(j)
       bc(j) = bedge(j)*(1.0d0-ez(j))
    enddo
    do j=1,ng
       f(j) = min(kom_fmax,max(kom_fmin,f0(j)))
    enddo

    ok = .false.
    do niter=1,kom_maxiter
       do j=1,ng-1
          u(j) = g(j)*(1.0d0-bc(j)*f(j))
          a(j) = g(j)*(ez(j)+bc(j)*f(j+1))
          q(j) = g(j)*bc(j)*f(j)*f(j+1)
       enddo
       do j=1,ng
          rhs(j) = w(j)*f0(j)          ! the true f0, not the limited one
          if (j.lt.ng) rhs(j) = rhs(j)+q(j)
          if (j.gt.1) rhs(j) = rhs(j)-q(j-1)
       enddo
       call kom_tridiag(ng,w,a,u,rhs,fnew)
       change = 0.0d0
       do j=1,ng
          if (.not.(abs(fnew(j)).lt.1.0d99)) return     ! also catches NaN
          fnew(j) = min(1.0d0,max(0.0d0,fnew(j)))
          change = max(change,abs(fnew(j)-f(j))/max(f(j),fnew(j),kom_fmin))
          f(j) = fnew(j)
       enddo
       if (change.lt.kom_tol) then
          ok = .true.
          exit
       endif
    enddo
    niter = min(niter,kom_maxiter)
    if (.not.ok) return

    do j=1,ng-1
       u(j) = g(j)*(1.0d0-bedge(j)*f(j))
       a(j) = g(j)*ez(j)*(1.0d0-bedge(j)*f(j+1))
    enddo
    do j=1,ng
       rhs(j) = w(j)*f0(j)
    enddo
    call kom_tridiag(ng,w,a,u,rhs,f)
    do j=1,ng
       if (.not.(f(j).ge.0.0d0.and.f(j).le.fcap)) ok = .false.
    enddo

  end subroutine kom_step

  subroutine kom_implicit(ng, w, h, theta, f0, T, Gam, bedge, dtau, f, niter, info)

    ! advance f0 >= 0 by dtau [cm, if Gam is Gamma/c]. If the step fails, repeat it
    ! with b = 1, the isotropic form of the paper, then in 2, 4, .. 64 sub-steps.
    ! info = 0: solved, 1: with b = 1, 2: with sub-steps, -1: all failed, f = f0

    integer, intent(in) :: ng
    real*8, intent(in) :: w(ng), h(ng-1), theta(ng-1), f0(ng), T, Gam(ng-1), bedge(ng-1), dtau
    real*8, intent(out) :: f(ng)
    integer, intent(out) :: niter        ! Newton iterations, largest over the steps tried
    integer, intent(out) :: info
    real*8 :: fold(ng), b1(ng-1), fcap
    integer :: ihalf, nsub, isub, it
    logical :: ok

    fcap = max(1.0d0,maxval(f0))*kom_fcap
    call kom_step(ng,w,h,theta,f0,T,Gam,bedge,dtau,fcap,f,niter,ok)
    info = 0
    if (ok) return

    b1 = 1.0d0
    do ihalf=0,kom_maxhalvings
       if (ihalf.eq.0.and.all(bedge.ge.1.0d0)) cycle    ! just tried
       nsub = 2**ihalf
       fold = f0
       do isub=1,nsub
          call kom_step(ng,w,h,theta,fold,T,Gam,b1,dtau/dble(nsub),fcap,f,it,ok)
          niter = max(niter,it)
          if (.not.ok) exit
          fold = f
       enddo
       if (ok) then
          info = 1
          if (ihalf.gt.0) info = 2
          return
       endif
    enddo
    info = -1
    f = f0

  end subroutine kom_implicit

  subroutine kom_fluid_to_lab(ng, eps, E, F, J, dJ, W, v, X, dE, dF, nguard, ok)

    ! change of the lab-frame moments for a change dJ of the fluid-frame energy
    ! densities of all groups. The source is isotropic in the fluid frame:
    ! dE = W^2 dJ, dF = X W^2 v dJ. The number density in the lab frame is
    ! W (E - v F/X)/eps = W (J + v H)/eps and changes by W dJ/eps.
    !
    ! Safeguard: an isotropic source can take more than a group with |F| ~ E holds.
    ! Such a group loses the same part of E and F, 1-J*/J: E > 0 and |F| <= X E stay
    ! true. That changes its number by (1 + v H/J) dJ instead of dJ; the difference
    ! goes to the next group below that takes it (then above), so that the total
    ! number is conserved. ok = .false.: no group could take it, dE = dF = 0.

    integer, intent(in) :: ng
    real*8, intent(in) :: eps(ng)
    real*8, intent(in) :: E(ng), F(ng)   ! lab-frame energy density and flux, |F| <= X E
    real*8, intent(in) :: J(ng), dJ(ng)  ! fluid frame, J+dJ > 0
    real*8, intent(in) :: W, v, X
    real*8, intent(out) :: dE(ng), dF(ng)
    integer, intent(out) :: nguard       ! groups with the safeguard
    logical, intent(out) :: ok
    real*8 :: d, r, carry, num, tot, keep(2)
    logical :: guarded(ng), done
    integer :: g

    nguard = 0
    ok = .true.
    carry = 0.0d0                        ! number still to be given to a group, times W^-1
    guarded = .false.
    do g=ng,1,-1
       d = dJ(g)+carry*eps(g)
       call isotropic(g,d,done)
       if (done) then
          carry = 0.0d0
       else
          guarded(g) = .true.
          nguard = nguard+1
          r = max(dJ(g)/J(g),-1.0d0+1.0d-12)      ! E > 0 also after rounding
          dE(g) = r*E(g)
          dF(g) = r*F(g)
          carry = carry+(dJ(g)-(dE(g)-v*dF(g)/X))/eps(g)
       endif
    enddo
    if (carry.eq.0.0d0) return

    ! left over at the bottom: first group from below that takes it
    do g=1,ng
       if (guarded(g)) cycle
       d = (dE(g)-v*dF(g)/X)+carry*eps(g)
       keep(1) = dE(g)
       keep(2) = dF(g)
       call isotropic(g,d,done)
       if (done) return
       dE(g) = keep(1)
       dF(g) = keep(2)
    enddo
    ! below rounding: nothing to conserve
    tot = 0.0d0
    do g=1,ng
       num = (E(g)-v*F(g)/X)/eps(g)
       tot = tot+num
    enddo
    if (abs(carry).le.1.0d-16*tot) return
    ok = .false.
    dE = 0.0d0
    dF = 0.0d0

  contains

    subroutine isotropic(g, d, done)
      ! the regular change, if the group stays physical
      integer, intent(in) :: g
      real*8, intent(in) :: d
      logical, intent(out) :: done
      dE(g) = W**2*d
      dF(g) = X*W**2*v*d
      done = d.ge.0.0d0.or.(E(g)+dE(g).gt.0.0d0.and.abs(F(g)+dF(g)).le.X*(E(g)+dE(g)))
    end subroutine isotropic

  end subroutine kom_fluid_to_lab

end module kompaneets_kernels

#ifndef KOMPANEETS_STANDALONE

subroutine M1_Kompaneets(dts_lab)

  ! Called between M1_implicitstep and M1_conservativeupdate: changes q_M1 and
  ! gives the energy and momentum to M1_matter_source. Uses the temperature and Ye
  ! that also went into eas. The damping of the flux by scattering is in eas(:,:,:,3).

  use GR1D_module
  use kompaneets_kernels
  use nulibtable, only : nulibtable_energies,nulibtable_etop,nulibtable_ebottom
  implicit none

  real*8, intent(in) :: dts_lab
  real*8 :: dts                          ! time step of a zone, as in M1_implicitstep

  real*8 :: wgt(number_groups),h(number_groups-1),eint(number_groups-1),theta(number_groups-1)
  real*8 :: Gam(number_groups-1),wn(number_groups-1),bedge(number_groups-1)
  real*8 :: f0(number_groups),f(number_groups),hflux(number_groups),chi(number_groups)
  real*8 :: oneW,W2,onev,v2,oneX,invX,invX2,onealp,g_i,dtau
  real*8 :: Jold,Jfloor,dJ(number_groups),dE(number_groups),dF(number_groups)
  real*8 :: ecen(number_groups)
  logical :: ok
  real*8 :: sumdE,sumdF,oneE,oneF,oneeddy,fmax
  real*8 :: xrho,xtemp,xye,nn,np,SA
  real*8 :: eosdummy(17),xneut,xprot
  integer :: keytemp,keyerr
  integer :: i,j,k,niter,info,nguard
  ! events since the last message: failed solves, redone with b = 1, sub-stepped, no change of E and F possible,
  ! groups with the safeguard of kom_fluid_to_lab
  integer :: nev(5),kfail
  integer, save :: nevsum(5) = 0
  real*8, save :: fmaxsum = 0.0d0
  logical, save :: first_fail = .true.

  if (eoskey.ne.3) stop "M1_Kompaneets: needs the nuclear EOS (eoskey = 3)"
  if (M1_testcase_number.ne.0) stop "M1_Kompaneets: not for the M1 test cases"

  ecen = nulibtable_energies/nulib_energy_gf
  call kom_grid(number_groups,nulibtable_ebottom/nulib_energy_gf,nulibtable_etop/nulib_energy_gf, &
       ecen,wgt,h,eint,theta)

  nev = 0
  kfail = 0
  fmax = 0.0d0

  !$OMP PARALLEL DO PRIVATE(dts,Gam,wn,bedge,f0,f,hflux,chi,oneW,W2,onev,v2,oneX,invX,invX2, &
  !$OMP onealp,g_i,dtau,Jold,Jfloor,dJ,dE,dF,ok,sumdE,sumdF,oneE,oneF,oneeddy,xrho,xtemp,xye,nn,np,SA, &
  !$OMP eosdummy,xneut,xprot,keytemp,keyerr,i,j,niter,info,nguard) REDUCTION(+:nev) REDUCTION(max:kfail,fmax) &
  !$OMP SCHEDULE(dynamic,4)
  do k=ghosts1+1,M1_imaxradii

     ! metric, velocity and time step as in M1_implicitstep (M1_frame: with rotation W_M1, v_M1 are not W, v)
     dts = dts_lab/gam_M1(k)
     if (GR) then
        onealp = alp(k)
        oneX = X(k)
     else
        onealp = 1.0d0
        if (do_effectivepotential) onealp = alp(k)
        oneX = 1.0d0
     endif
     if (v_order.eq.-1) then
        if (GR) then
           oneW = W_M1(k)
           onev = v_M1(k)
        else
           onev = v1(k)
           oneW = 1.0d0/sqrt(1.0d0-onev**2)
        endif
     else
        oneW = 1.0d0
        onev = 0.0d0
     endif
     W2 = oneW**2
     v2 = onev**2
     invX = 1.0d0/oneX
     invX2 = invX**2

     ! free nucleons: massfrac_n and massfrac_p lag behind and are 0 after a restart
     xrho = min(EoS_rhomax,max(EoS_rhomin,rho(k)/rho_gf))
     xtemp = min(EoS_tempmax,max(EoS_tempmin,temp(k)))
     xye = min(EoS_yemax,max(EoS_yemin,ye(k)))
     keytemp = 1
     keyerr = 0
#if HAVE_NUC_EOS
     call nuc_eos_full(xrho,xtemp,xye,eosdummy(1),eosdummy(2),eosdummy(3), &
          eosdummy(4),eosdummy(5),eosdummy(6),eosdummy(7),eosdummy(8), &
          eosdummy(9),xneut,xprot,eosdummy(12),eosdummy(13),eosdummy(14), &
          eosdummy(15),eosdummy(16),eosdummy(17),keytemp,keyerr,eos_rf_prec)
     if (keyerr.ne.0) then
        write(6,*) "EOS PROBLEM in M1_Kompaneets:",nt,k,xrho,xtemp,xye
        stop "This is bad!"
     endif
#else
     stop "M1_Kompaneets: needs the nuclear EOS"
#endif

     call kom_nucleons(xrho,xtemp,xye,xneut,xprot,kompaneets_suppression,nn,np,SA)
     call kom_gamma(number_groups,eint,xtemp,nn,np,SA,kom_sigma0,kom_icorr_default,Gam,wn)

     ! fluid-frame path length in cm
     dtau = onealp*dts/oneW*nulib_opacity_gf

     do i=1,number_species_to_evolve

        ! species 3 stands for four species
        g_i = 1.0d0
        if (i.eq.3) g_i = 4.0d0

        do j=1,number_groups
           Jold = max(q_M1_fluid(k,i,j,1),0.0d0)
           f0(j) = Jold*M1_moment_to_distro(j)/g_i
           hflux(j) = 0.0d0
           if (Jold.gt.0.0d0) hflux(j) = min(1.0d0,oneX*abs(q_M1_fluid(k,i,j,2))/(oneW*Jold))
           chi(j) = q_M1_extra(k,i,j,4)
        enddo

        fmax = max(fmax,maxval(f0))
        call kom_blocking(number_groups,f0,hflux,chi,SA,wn,bedge)
        call kom_implicit(number_groups,wgt,h,theta,f0,xtemp,Gam,bedge,dtau,f,niter,info)
        if (info.eq.1) nev(2) = nev(2)+1
        if (info.eq.2) nev(3) = nev(3)+1
        if (info.lt.0) then
           nev(1) = nev(1)+1
           kfail = max(kfail,k)
           cycle
        endif

        Jfloor = kom_empty*maxval(q_M1_fluid(k,i,:,1))
        do j=1,number_groups
           f(j) = max(f(j),min(f0(j),Jfloor*M1_moment_to_distro(j)/g_i))
           dJ(j) = g_i*(f(j)-f0(j))*M1_moment_to_distro_inverse(j)
        enddo
        call kom_fluid_to_lab(number_groups,ecen,q_M1(k,i,:,1),q_M1(k,i,:,2),max(q_M1_fluid(k,i,:,1),0.0d0),dJ, &
             oneW,onev,oneX,dE,dF,nguard,ok)
        if (.not.ok) nev(4) = nev(4)+1
        nev(5) = nev(5)+nguard

        sumdE = 0.0d0
        sumdF = 0.0d0
        oneeddy = 0.0d0
        do j=1,number_groups
           q_M1(k,i,j,1) = q_M1(k,i,j,1)+dE(j)
           q_M1(k,i,j,2) = q_M1(k,i,j,2)+dF(j)
           ! rounding, in a beamed group that lost almost everything
           if (abs(q_M1(k,i,j,2)).gt.oneX*q_M1(k,i,j,1)) q_M1(k,i,j,2) = sign((1.0d0-1.0d-8)*oneX*q_M1(k,i,j,1),q_M1(k,i,j,2))
           sumdE = sumdE+dE(j)
           sumdF = sumdF+dF(j)
           oneeddy = oneeddy+q_M1(k,i,j,3)*dE(j)

           ! same expressions as at the end of M1_implicitstep
           oneE = q_M1(k,i,j,1)
           oneF = q_M1(k,i,j,2)
           q_M1_fluid(k,i,j,1) = oneE*W2 - 2.0d0*oneF*W2*onev*invX + &
                q_M1(k,i,j,3)*oneE*W2*v2*invX2
           q_M1_fluid(k,i,j,2) = -(oneE*oneW - oneF*oneW*onev*invX)*W2*onev*invX + &
                W2*oneW*oneF*invX2 - q_M1(k,i,j,3)*oneE*invX2**2*W2*oneW*onev*oneX
        enddo

        ! read by con2GR and GR_alp in M1_conservativeupdate
        energy_nu(k) = energy_nu(k) + 4.0d0*pi*sumdE
        mom_nu(k) = mom_nu(k) + 4.0d0*pi*sumdF
        press_nu(k) = press_nu(k) + 4.0d0*pi*oneeddy*invX2**2

        ! what the neutrinos lose goes to matter; no exchange of lepton number
        M1_matter_source(k,2) = M1_matter_source(k,2) - sumdF*invX/dts
        M1_matter_source(k,3) = M1_matter_source(k,3) - sumdE/dts
        src_M1(k,i) = src_M1(k,i) - sumdE/dts

     enddo
  enddo
  !$OMP END PARALLEL DO

  ! at most one message per 100 steps
  nevsum = nevsum+nev
  fmaxsum = max(fmaxsum,fmax)
  if (nev(1).gt.0.and.first_fail) then
     write(*,*) "warning: M1_Kompaneets: no solution, spectra unchanged: zones/species",nev(1),"outermost zone",kfail,"nt",nt
     first_fail = .false.
  endif
  if (mod(nt,100).eq.0) then
     if (nevsum(1).gt.0) write(*,*) "warning: M1_Kompaneets: no solution, spectra unchanged:",nevsum(1),"since last message, nt",nt
     if (any(nevsum(2:4).gt.0)) write(*,'(a,i10,a,3i8,a,i9,a,f10.6)') " M1_Kompaneets nt",nt, &
          ": solved with b=1, sub-steps, not applied",nevsum(2:4),"; safeguarded groups",nevsum(5),"; largest f",fmaxsum
     nevsum = 0
     fmaxsum = 0.0d0
  endif

end subroutine M1_Kompaneets

#endif
