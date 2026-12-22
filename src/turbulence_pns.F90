!-*-f90-*-
! PNS convection in STIR, step by step from standard STIR, with the gain region unchanged
! (docs/STIR_master_dev.tex item 5; history of the tried variants in docs/STIR_PNS_log.tex).
! Step 1 (pns_paid): the PNS convective region of each step (find_PNS_convective_region), searched
!   for only where rho > rho_pns_min (1e11) and behind the shock.
! Step 2 (pns_paid): in that region the gas pays for the buoyancy production (turbulence_sources).
! Step 3 (pns_paid_total): in that region omega^2 is the code's operator for the fluid of matter
!   + w * equilibrium trapped neutrinos, e + w E_nu, P + w P_nu (omega2_total_eP), with the M1
!   trapping weight w = 1 - <a_asym> (trap_weight); the region is found on this omega^2.
module turbulence_pns

  implicit none
  private
  public :: zone_average, find_PNS_convective_region, omega2_total_eP, pns_paid_region, paid_active, &
       pns_paid_iout

  real*8, parameter :: hbarc = 1.97327d-11      ! MeV cm
  real*8, parameter :: mev_erg = 1.602177d-6
  real*8, parameter :: amu = 1.66054d-24
  real*8, parameter :: c2 = 2.99792458d10**2
  ! zones of the PNS region of this step, where the gas pays for the buoyancy production
  logical, allocatable, save :: paid_zone(:)
  ! outermost zone of that region this step (0: none); used by the penetration zone (E4)
  integer, save :: pns_paid_iout = 0

contains

  ! Average of f over bv_nzones zones on each side of zone i, with triangular weights
  ! n+1-|j-i| times the zone width. Fewer zones next to ia and ib, to stay centred.
  ! Used for the detection of the region only.
  real*8 function zone_average(f, i, ia, ib)
    use GR1D_module, only: n1, x1i, bv_nzones
    real*8, intent(in) :: f(n1)
    integer, intent(in) :: i, ia, ib
    integer :: j, n
    real*8 :: wj, wsum
    n = min(bv_nzones, i-ia, ib-i)
    zone_average = 0.0d0
    wsum = 0.0d0
    do j=i-n,i+n
       wj = dble(n+1-abs(j-i)) * (x1i(j+1) - x1i(j))
       zone_average = zone_average + wj*f(j)
       wsum = wsum + wj
    enddo
    zone_average = zone_average/wsum
  end function zone_average

  ! The convective layer is close to neutral: there the zone-averaged omega2, in units
  ! of g/H_P, is ~1e-3 or less in size, and it drops below -1e-2 just outside. The region
  ! (zones ia to ib) is the largest group of contiguous zones in ifirst..ilast with a value
  ! above -bv_eps_neutral and rho > rho_pns_min. The group needs at least 3 zones, at least
  ! one of them with omega2 > 0, and it must reach beyond 5 km, where v_turb is allowed.
  ! ia = ib = 0 if there is none. omega2 is the local (unaveraged) omega2_BV of this step.
  subroutine find_PNS_convective_region(omega2, ifirst, ilast, ia, ib)
    use GR1D_module, only: n1, x1, GR, alp, dphidr, press, rho, rho_gf, length_gf, &
         rho_pns_min, bv_eps_neutral
    real*8, intent(in) :: omega2(n1)
    integer, intent(in) :: ifirst, ilast
    integer, intent(out) :: ia, ib
    integer :: i, istart
    logical :: neutral
    real*8 :: omega2_scale
    ia = 0
    ib = 0
    istart = 0   ! first zone of the current group, 0: not in a group
    do i=ifirst,ilast+1
       neutral = .false.
       if (i .le. ilast) then
          if (rho(i) .gt. rho_pns_min*rho_gf) then
             omega2_scale = dphidr(i)**2*rho(i)/press(i)   ! g/H_P
             if (GR) omega2_scale = omega2_scale*alp(i)**2
             neutral = zone_average(omega2, i, ifirst, ilast) .gt. -bv_eps_neutral*omega2_scale
          endif
       endif
       if (neutral) then
          if (istart .eq. 0) istart = i
       else if (istart .gt. 0) then
          ! the group istart to i-1 is complete: keep it if it is the largest so far
          if (i-istart .ge. 3 .and. i-istart .gt. ib-ia+1 .and. &
               x1(i-1)/length_gf .gt. 5.0d5 .and. any(omega2(istart:i-1) .gt. 0.0d0)) then
             ia = istart
             ib = i-1
          endif
          istart = 0
       endif
    enddo
  end subroutine find_PNS_convective_region

  ! M1 trapping weight of zone i: w = 1 - <a_asym>, a_asym = tanh(1/(X^2 kappa dr)) per group and
  ! species as in M1_explicitterms, averaged with the M1 fluid-frame energy density E
  real*8 function trap_weight(i)
    use GR1D_module, only: x1, X, GR, q_M1_fluid, eas, number_species, number_groups
    integer, intent(in) :: i
    integer :: k, g
    real*8 :: num, den, xx, a
    num = 0.0d0
    den = 0.0d0
    do k=1,number_species
       do g=1,number_groups
          xx = (eas(i,k,g,2) + eas(i,k,g,3))*(x1(i+1)-x1(i))
          if (GR) xx = xx*X(i)**2
          a = 1.0d0
          if (xx .gt. 0.0d0) a = min(1.0d0, tanh(1.0d0/xx))
          num = num + a*q_M1_fluid(i,k,g,1)
          den = den + q_M1_fluid(i,k,g,1)
       enddo
    enddo
    trap_weight = 0.0d0
    if (den .gt. 0.0d0) trap_weight = 1.0d0 - num/den
  end function trap_weight

  ! Matter and equilibrium-neutrino parts at (rho cgs, T MeV, Ye): fm = (P, e, s, Ye) of the matter,
  ! fn = (P_nu, E_nu/c^2 in GR or 0, s_nu, Y_nu); the fluid with weight w is fm + w fn.
  ! nu_e at mu = munu of the table, anti-nu_e at -munu, 4 heavy species at mu = 0, massless Fermi-Dirac.
  subroutine total_parts(rho, temp, ye, fm, fn, keyerr)
    use GR1D_module, only: GR
    real*8, intent(in) :: rho, temp, ye
    real*8, intent(out) :: fm(4), fn(4)
    integer, intent(out) :: keyerr
    real*8 :: xt, xeps, xprs, xent, xcs2, xdedt, xdpderho, xdpdrhoe, xmunu
    real*8 :: pi, k, eta, nnet, ee, ex, nb
    pi = 4.0d0*atan(1.0d0)
    xt = temp
    xeps = 0.0d0
    xent = 0.0d0
    keyerr = 0
#if HAVE_NUC_EOS
    call nuc_eos_short(rho, xt, ye, xeps, xprs, xent, xcs2, xdedt, xdpderho, xdpdrhoe, xmunu, &
         1, keyerr, 1.0d-9)
#else
    stop "pns_paid_total needs the nuclear EOS"
#endif
    if (keyerr .ne. 0) return
    k = 1.0d0/(2.0d0*pi**2*hbarc**3)
    eta = xmunu/temp
    nnet = k*temp**3*(eta**3 + pi**2*eta)/3.0d0
    ee = k*temp**4*(7.0d0*pi**4/60.0d0 + pi**2*eta**2/2.0d0 + eta**4/4.0d0)
    ex = 4.0d0*k*temp**4*7.0d0*pi**4/120.0d0
    nb = rho/amu
    fm(1) = xprs
    fn(1) = (ee+ex)/3.0d0*mev_erg
    if (GR) then
       fm(2) = rho*(1.0d0 + xeps/c2)
       fn(2) = (ee+ex)*mev_erg/c2
    else
       fm(2) = rho
       fn(2) = 0.0d0
    endif
    fm(3) = xent
    fn(3) = ((4.0d0/3.0d0)*(ee+ex) - xmunu*nnet)/temp/nb
    fm(4) = ye
    fn(4) = nnet/nb
  end subroutine total_parts

  ! (de/dP)_{S,L} (cgs) from the Jacobian jac (rows P, S, L; columns rho, T, Ye) and de = d e/d(rho, T, Ye)
  subroutine dedP(jac, de, dP, ok)
    real*8, intent(in) :: jac(3,3), de(3)
    real*8, intent(out) :: dP
    logical, intent(out) :: ok
    real*8 :: det
    det = jac(1,1)*(jac(2,2)*jac(3,3)-jac(2,3)*jac(3,2)) - jac(1,2)*(jac(2,1)*jac(3,3)-jac(2,3)*jac(3,1)) &
         + jac(1,3)*(jac(2,1)*jac(3,2)-jac(2,2)*jac(3,1))
    ok = det .ne. 0.0d0
    dP = 0.0d0
    if (.not. ok) return
    ! de . (first column of the inverse) = de . d(rho, T, Ye)/dP at fixed S, L
    dP = ( de(1)*(jac(2,2)*jac(3,3)-jac(2,3)*jac(3,2)) &
         - de(2)*(jac(2,1)*jac(3,3)-jac(2,3)*jac(3,1)) &
         + de(3)*(jac(2,1)*jac(3,2)-jac(2,2)*jac(3,1)) )/det
  end subroutine dedP

  ! Step 3: the code's omega^2 = bv_pref (d_r e - d_r P / c_s^2) for the fluid of matter
  ! + w * equilibrium neutrinos, w = trap_weight(i) of each zone:
  !   e_tot = rho(1+eps) + w E_nu/c^2,  P_tot = P + w P_nu,
  !   1/c_tot^2 = 1/c_s^2 + [ (de/dP)_{S,L}|_w - (de/dP)_{s,Ye}|_0 ]  (finite-difference Jacobian),
  ! S = s + w s_nu, L = Ye + w Y_nu, w fixed in the derivative (the parcel keeps its trapping);
  ! the gradients of e_tot and P_tot contain grad w. With w = 0 it is the code's omega^2 exactly.
  ! After bounce, behind the shock, inside the M1 grid; omega2 unchanged elsewhere.
  subroutine omega2_total_eP(bv_pref, omega2)
    use GR1D_module, only: n1, ghosts1, x1, rho, temp, ye, eps, press, cs2, GR, ishock, bounce, &
         M1_imaxradii, rho_gf, press_gf, w_trap
    use Grad_module
    real*8, intent(in) :: bv_pref(n1)
    real*8, intent(inout) :: omega2(n1)
    integer :: i, j, ifirst, ilast, keyerr
    real*8 :: w(n1), etot(n1), ptot(n1), detot(n1), dptot(n1), r, t, y, hh(3)
    real*8 :: fm0(4), fn0(4), fmp(4), fnp(4), fmm(4), fnm(4)
    real*8 :: jw(3,3), j0(3,3), dew(3), de0(3), dPw, dP0, inv_c2
    logical :: okw, ok0

    if (.not. bounce) return
    ifirst = ghosts1+1
    ilast  = min(n1-ghosts1, M1_imaxradii-1)
    if (ishock(1).gt.2) ilast = min(ilast, ishock(1)+ghosts1-3)

    ! e_tot and P_tot in code units, as in Brunt_Vaisala; neutrino part where w > 0 (ifirst..ilast+1)
    if (GR) then
       etot(:) = rho(:)*(1.0d0 + eps(:))
    else
       etot(:) = rho(:)
    endif
    ptot(:) = press(:)
    w(:) = 0.0d0
    do i=ifirst,ilast+1
       w(i) = trap_weight(i)
       if (w(i) .le. 0.0d0) cycle
       call total_parts(rho(i)/rho_gf, temp(i), ye(i), fm0, fn0, keyerr)
       if (keyerr .ne. 0) then
          w(i) = 0.0d0
          cycle
       endif
       etot(i) = etot(i) + w(i)*fn0(2)*rho_gf
       ptot(i) = ptot(i) + w(i)*fn0(1)*press_gf
    enddo
    detot = Gradient_3pts(etot, x1)
    dptot = Gradient_3pts(ptot, x1)
    w_trap(:) = w(:)

    do i=ifirst+1,ilast
       if (w(i-1) .le. 0.0d0 .and. w(i) .le. 0.0d0 .and. w(i+1) .le. 0.0d0) cycle
       inv_c2 = 1.0d0/cs2(i)
       if (w(i) .gt. 0.0d0) then
          r = rho(i)/rho_gf
          t = temp(i)
          y = ye(i)
          hh = (/ 0.15d0*r, 0.055d0*t, 0.01d0 /)
          keyerr = 0
          do j=1,3
             select case (j)
             case (1)
                call total_parts(r+hh(1), t, y, fmp, fnp, keyerr)
                if (keyerr .eq. 0) call total_parts(r-hh(1), t, y, fmm, fnm, keyerr)
             case (2)
                call total_parts(r, t+hh(2), y, fmp, fnp, keyerr)
                if (keyerr .eq. 0) call total_parts(r, t-hh(2), y, fmm, fnm, keyerr)
             case (3)
                call total_parts(r, t, y+hh(3), fmp, fnp, keyerr)
                if (keyerr .eq. 0) call total_parts(r, t, y-hh(3), fmm, fnm, keyerr)
             end select
             if (keyerr .ne. 0) exit
             j0(1,j) = (fmp(1)-fmm(1))/(2.0d0*hh(j))
             j0(2,j) = (fmp(3)-fmm(3))/(2.0d0*hh(j))
             j0(3,j) = (fmp(4)-fmm(4))/(2.0d0*hh(j))
             de0(j)  = (fmp(2)-fmm(2))/(2.0d0*hh(j))
             jw(1,j) = j0(1,j) + w(i)*(fnp(1)-fnm(1))/(2.0d0*hh(j))
             jw(2,j) = j0(2,j) + w(i)*(fnp(3)-fnm(3))/(2.0d0*hh(j))
             jw(3,j) = j0(3,j) + w(i)*(fnp(4)-fnm(4))/(2.0d0*hh(j))
             dew(j)  = de0(j)  + w(i)*(fnp(2)-fnm(2))/(2.0d0*hh(j))
          enddo
          if (keyerr .eq. 0) then
             call dedP(jw, dew, dPw, okw)
             call dedP(j0, de0, dP0, ok0)
             ! (g cm^-3)/(erg cm^-3) to code units (c = 1): times rho_gf/press_gf
             if (okw .and. ok0) inv_c2 = inv_c2 + (dPw - dP0)*rho_gf/press_gf
          endif
       endif
       omega2(i) = bv_pref(i)*(detot(i) - dptot(i)*inv_c2)
    enddo
  end subroutine omega2_total_eP

  ! .true. if zone i is in the PNS region where the gas pays for the buoyancy (pns_paid)
  logical function paid_active(i)
    integer, intent(in) :: i
    paid_active = .false.
    if (allocated(paid_zone)) paid_active = paid_zone(i)
  end function paid_active

  ! Step 1: the PNS region of this step (find_PNS_convective_region on the local omega2; its only
  ! boundary to the gain region is rho > rho_pns_min, set to 1e11 for this model). No extension.
  ! Edges in pns_conv_rin, pns_conv_rout (0: none).
  subroutine pns_paid_region(omega2)
    use GR1D_module, only: n1, ghosts1, x1, ishock, bounce, pns_conv_rin, pns_conv_rout
    real*8, intent(in) :: omega2(n1)
    integer :: ifirst, ilast, ia, ib
    if (.not. allocated(paid_zone)) allocate(paid_zone(n1))
    paid_zone(:) = .false.
    pns_paid_iout = 0
    pns_conv_rin = 0.0d0
    pns_conv_rout = 0.0d0
    if (.not. bounce) return
    ifirst = ghosts1+1
    ilast  = n1-ghosts1
    if (ishock(1).gt.2) ilast = min(ilast, ishock(1)+ghosts1-3)
    call find_PNS_convective_region(omega2, ifirst, ilast, ia, ib)
    if (ia .eq. 0) return
    paid_zone(ia:ib) = .true.
    pns_paid_iout = ib
    pns_conv_rin = x1(ia)
    pns_conv_rout = x1(ib)
  end subroutine pns_paid_region

end module turbulence_pns
