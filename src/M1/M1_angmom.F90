!-*-f90-*-
! Angular momentum carried by neutrinos and the shift of their energies in rotating gas (M1_rotation_level = 2).
! Equations and tests: docs/M1_rotation.pdf.
!
! The moments are those of the observer who rotates with the gas, see M1_frame.F90. jgas = gam vphi r, Omega = vphi/r. vphi is the
! velocity at the equator, averages over the sphere have 2/3.
! A = r T^t_phi is the angular momentum of the neutrinos per lab volume, without the 2/3 of the average, as q(:,5) of the gas. L_M1 = X A is
! stored, per steradian as E, summed over energy groups.
!   Fphi = (A/(r gam^2) - vphi (E+Pphi))/(1+2/3 vphi^2)   flux along the rotation seen by the observer, 0 for trapped neutrinos.
!          hphi = Fphi/E is taken to be the same for all groups
!   Prphi = s Fphi                                         from the M1 closure in the gas frame, see M1_phi_transport
!   dL/dt + div(alp r gam (vphi F + Prphi)) = -alp X (torque on the gas)
!   torque = jgas (energy given to the gas) + r gam kappa Fphi
! The gas gets the torque and the work 2/3 Omega torque on top of the energy at fixed angular momentum: the same heat as before.
! Energy equation and shift between groups: + 2/3 gam^2 (Omega^2 r F - r dOmega/dr Prphi)      (gcen_M1, hrot_M1)
! Flux equation: + 2/3 gam^2 (Omega^2 r (E+Pphi) + 2 Omega Fphi)                             (gflux_M1, gcen_M1)
! What advances is gam (E + 2/3 vphi Fphi) and gam (F + 2/3 vphi Prphi): corrected at the end of M1_angmom.
! Shear (radiative viscosity), not part of the M1 closure: Prphi = -(4+s)/15 E lambda gam^2 r dOmega/dr per group, lambda = 1/(kappa+1/r),
! s = dln(lambda)/dln(energy): 4/15 for constant opacity, 2/15 for opacity ~ energy^2 (Guilet et al. 2015). Times 1-2F/E, twice the
! part of the neutrinos that moves inwards, for two half-isotropic streams. Its work shifts the energies (hvis_M1).
! Not included: broadening of the spectrum, latitude, Fphi in the closure (no effect in the tests).

subroutine M1_energy_phi(k,i,q,E,EP)

  ! E and E + Pphi summed over groups
  use GR1D_module, only : number_groups,number_species,n1,X
  implicit none
  integer, intent(in) :: k,i
  real*8, intent(in) :: q(n1,number_species,number_groups,3)
  real*8, intent(out) :: E,EP

  E = sum(q(k,i,:,1))
  EP = sum(q(k,i,:,1)*(1.5d0-0.5d0*q(k,i,:,3)/X(k)**2))

end subroutine M1_energy_phi

! ******************************************************************

real*8 function M1_phi_transport(E,F,P,chi,Wr,vr)

  ! s = Prphi/Fphi. Gas frame: Krphi = (3 chi-1)/2 Hr Hphi J/H^2, then a radial boost. F and P without factors X, chi from the closure
  implicit none
  real*8, intent(in) :: E,F,P,chi,Wr,vr
  real*8 :: Jn,h,c

  Jn = Wr**2*(E-2.0d0*vr*F+vr**2*P)
  h = 0.0d0
  if (Jn.gt.0.0d0) h = max(-1.0d0,min(1.0d0,Wr**2*((1.0d0+vr**2)*F-vr*(E+P))/Jn))
  if (abs(h).gt.1.0d-3) then
     c = 0.5d0*(3.0d0*chi-1.0d0)/h
  else
     c = 0.6d0*h                      ! limit of the maximum entropy closure
  endif
  c = max(-1.0d0,min(1.0d0,c))
  M1_phi_transport = (c+vr)/(1.0d0+c*vr)

end function M1_phi_transport

! ******************************************************************

subroutine M1_shear_lambda(iz,is,lam)

  ! (4+s)/15 lambda of each group. The slope comes from the neighbouring groups
  use GR1D_module, only : number_groups,eas,x1,M1_rotation_shear
  use nulibtable, only : nulibtable_logenergies
  implicit none
  integer, intent(in) :: iz,is
  real*8, intent(out) :: lam(number_groups)
  real*8 :: l0(number_groups)
  integer :: j,jl,jr

  lam = 0.0d0
  if (.not.M1_rotation_shear) return
  l0 = 1.0d0/(eas(iz,is,:,2)+eas(iz,is,:,3)+1.0d0/x1(iz))
  do j=1,number_groups
     jl = max(1,j-1)
     jr = min(number_groups,j+1)
     lam(j) = l0(j)*max(0.0d0,4.0d0+log(l0(jr)/l0(jl))/(nulibtable_logenergies(jr)-nulibtable_logenergies(jl)))/15.0d0
  enddo

end subroutine M1_shear_lambda

! ******************************************************************

subroutine M1_rotation_shift

  ! before the explicit terms: hphi_M1 and the terms of the energy and flux equations
  use GR1D_module
  implicit none
  real*8, external :: M1_phi_transport
  real*8 :: dom,Esum,EP,lam(number_groups),dl,dr,s
  integer :: iz,is,j

  gflux_M1 = 0.0d0
  gcen_M1 = 0.0d0
  hvis_M1 = 0.0d0
  hrot_M1 = 0.0d0
  hphi_M1 = 0.0d0
  if (.not.M1_carry_j) return

  do iz=ghosts1+1,M1_imaxradii
     gcen_M1(iz) = twothirds*(gam_M1(iz)*vphi(iz))**2/x1(iz)
     dom = 0.0d0                      ! r dOmega/dr
     if (iz.gt.ghosts1+1) dom = x1(iz)*(vphi(iz+1)/x1(iz+1)-vphi(iz-1)/x1(iz-1))/(x1(iz+1)-x1(iz-1))/X(iz)
     do is=1,number_species_to_evolve
        call M1_energy_phi(iz,is,q_M1,Esum,EP)
        hphi_M1(iz,is) = (L_M1(iz,is)/(X(iz)*x1(iz)*gam_M1(iz)**2)-vphi(iz)*EP)/(1.0d0+twothirds*vphi(iz)**2)/Esum
        hphi_M1(iz,is) = max(-1.0d0,min(1.0d0,hphi_M1(iz,is)))
        gflux_M1(iz,is) = gcen_M1(iz)+twothirds*2.0d0*gam_M1(iz)**2*vphi(iz)/x1(iz)*hphi_M1(iz,is)
        call M1_shear_lambda(iz,is,lam)
        do j=1,number_groups
           s = M1_phi_transport(q_M1(iz,is,j,1),q_M1(iz,is,j,2)/X(iz),q_M1(iz,is,j,3)*q_M1(iz,is,j,1)/X(iz)**2, &
                q_M1_extra(iz,is,j,4),W_M1(iz),v_M1(iz))
           hrot_M1(iz,is,j) = -twothirds*gam_M1(iz)**2*dom*s*hphi_M1(iz,is)
           hvis_M1(iz,is,j) = twothirds*gam_M1(iz)**4*dom**2*lam(j)* &
                max(0.0d0,1.0d0-2.0d0*abs(q_M1(iz,is,j,2))/(X(iz)*q_M1(iz,is,j,1)))
        enddo
     enddo
  enddo

  ! hphi at both sides of the interfaces, minmod
  do is=1,number_species_to_evolve
     hphip_M1(:,is) = hphi_M1(:,is)
     hphim_M1(:,is) = hphi_M1(:,is)
     do iz=ghosts1+2,M1_imaxradii-1
        dl = (hphi_M1(iz,is)-hphi_M1(iz-1,is))/(x1(iz)-x1(iz-1))
        dr = (hphi_M1(iz+1,is)-hphi_M1(iz,is))/(x1(iz+1)-x1(iz))
        s = 0.0d0
        if (dl*dr.gt.0.0d0) s = sign(min(abs(dl),abs(dr)),dl)
        hphip_M1(iz,is) = hphi_M1(iz,is)+s*(x1i(iz+1)-x1(iz))
        hphim_M1(iz,is) = hphi_M1(iz,is)+s*(x1i(iz)-x1(iz))
     enddo
     hphim_M1(M1_imaxradii+1,is) = hphi_M1(M1_imaxradii,is)
  enddo

end subroutine M1_rotation_shift

! ******************************************************************

subroutine M1_angmom_interface(k,is,a_asym,lmin,lmax,E,F,P,chi,Fint,Aint)

  ! Flux of A/r of one group through the interface between k and k+1, with the scheme of E in M1_explicitterms: the same speeds, the
  ! same blend of HLLE and diffusive flux. E, F, P, chi: left and right values as there. Units as Fint, the flux of E
  use GR1D_module
  implicit none
  integer, intent(in) :: k,is
  real*8, intent(in) :: a_asym,lmin,lmax,E(2),F(2),P(2),chi(2),Fint
  real*8, intent(out) :: Aint
  real*8, external :: M1_phi_transport
  real*8 :: om,b,g,a(2),T(2),h(2),Xs(2),Ws(2),vs(2),s,wgt,hllE,hllA
  integer :: n

  wgt = (x1i(k+1)-x1(k))/(x1(k+1)-x1(k))
  om = (1.0d0-wgt)*vphi(k)/x1(k)+wgt*vphi(k+1)/x1(k+1)
  b = om*x1i(k+1)
  g = 1.0d0/sqrt(1.0d0-twothirds*b**2)
  h = (/hphip_M1(k,is),hphim_M1(k+1,is)/)
  Xs = (/Xp(k),Xm(k+1)/)
  Ws = (/W_M1p(k),W_M1m(k+1)/)
  vs = (/v_M1p(k),v_M1m(k+1)/)
  do n=1,2
     s = M1_phi_transport(E(n),F(n)/Xs(n),P(n)*E(n)/Xs(n)**2,chi(n),Ws(n),vs(n))
     a(n) = g**2*E(n)*(b*(1.5d0-0.5d0*P(n)/Xs(n)**2)+(1.0d0+twothirds*b**2)*h(n))
     T(n) = g*(b*F(n)+Xs(n)*s*h(n)*E(n))
  enddo
  hllE = (lmax*F(1)-lmin*F(2)+lmax*lmin*(E(2)-E(1)))/(lmax-lmin)
  hllA = (lmax*T(1)-lmin*T(2)+lmax*lmin*(a(2)-a(1)))/(lmax-lmin)
  Aint = a_asym*hllA+(Fint-a_asym*hllE)*g*(b+0.75d0*0.5d0*(h(1)+h(2)))

end subroutine M1_angmom_interface

! ******************************************************************

subroutine M1_angmom_corotate

  ! start value: neutrinos rotate with the gas. After M1_frame
  use GR1D_module
  implicit none
  real*8 :: E,EP
  integer :: iz,is

  L_M1 = 0.0d0
  do is=1,number_species
     do iz=ghosts1+1,M1_imaxradii
        call M1_energy_phi(iz,is,q_M1,E,EP)
        L_M1(iz,is) = X(iz)*gam_M1(iz)**2*vphi(iz)*x1(iz)*EP
     enddo
  enddo

end subroutine M1_angmom_corotate

! ******************************************************************

subroutine M1_angmom(dts)

  ! After the implicit step (and the Kompaneets term), before M1_conservativeupdate: new L_M1 and torque_M1.
  ! src_M1: energy given to the gas by each species in the frame of the observer, as M1_matter_source(:,3)
  use GR1D_module
  implicit none
  real*8, intent(in) :: dts
  real*8, external :: M1_phi_transport
  real*8 :: fl(n1),shr(n1),lam(number_groups),dom,Esum,EP,kap,c,Astar,Anew,gam,vph,dtz,h,bQ,bS,dE,dF,E
  integer :: iz,is,j

  torque_M1 = 0.0d0
  if (.not.M1_carry_j) return

  do is=1,number_species_to_evolve
     shr = 0.0d0
     do iz=ghosts1+1,M1_imaxradii
        call M1_shear_lambda(iz,is,lam)
        shr(iz) = gam_M1(iz)**3*sum(max(0.0d0,q_M1_old(iz,is,:,1)-2.0d0*abs(q_M1_old(iz,is,:,2))/X(iz))*lam)
     enddo

     ! flux through the outer interface of each zone
     fl = 0.0d0
     do iz=ghosts1+1,M1_imaxradii
        fl(iz) = alpp(iz)/Xp(iz)*x1i(iz+1)**3*Aint_M1(iz,is)
     enddo
     J_escaped_M1 = J_escaped_M1 + twothirds*(4.0d0*pi)**2*dts*fl(M1_imaxradii)

     ! and by shear
     do iz=ghosts1+1,M1_imaxradii-1
        dom = (vphi(iz+1)/x1(iz+1)-vphi(iz)/x1(iz))/(x1(iz+1)-x1(iz))
        fl(iz) = fl(iz) - alpp(iz)/Xp(iz)*x1i(iz+1)**4*dom*0.5d0*(shr(iz)+shr(iz+1))
     enddo

     do iz=ghosts1+1,M1_imaxradii
        gam = gam_M1(iz)
        vph = vphi(iz)
        dtz = dts/gam
        Astar = (L_M1(iz,is)-dts*(fl(iz)-fl(iz-1))/((x1i(iz+1)-x1i(iz))*x1(iz)**2))/X(iz)
        call M1_energy_phi(iz,is,q_M1,Esum,EP)
        kap = sum((eas(iz,is,:,2)+eas(iz,is,:,3))*q_M1(iz,is,:,1))/max(Esum,1.0d-300)
        c = dts*alp(iz)*kap*W_M1(iz)/(1.0d0+twothirds*vph**2)
        Anew = (Astar - dts*gam*vph*x1(iz)*src_M1(iz,is) + c*gam*vph*x1(iz)*EP)/(1.0d0+c/gam)
        torque_M1(iz) = torque_M1(iz) + (Astar-Anew)/dts
        L_M1(iz,is) = X(iz)*Anew
        energy_nu(iz) = energy_nu(iz) + 4.0d0*pi*twothirds*vph/x1(iz)*Anew

        ! E + 2/3 vphi Fphi and F + 2/3 vphi Prphi have advanced, not E and F: take off the change of the second parts
        h = (Anew/(x1(iz)*gam**2)-vph*EP)/(1.0d0+twothirds*vph**2)/max(Esum,1.0d-300)
        h = twothirds*vph*max(-1.0d0,min(1.0d0,h))
        do j=1,number_groups
           E = q_M1(iz,is,j,1)
           bQ = h*E
           bS = bQ*X(iz)*M1_phi_transport(E,q_M1(iz,is,j,2)/X(iz),q_M1(iz,is,j,3)*E/X(iz)**2, &
                q_M1_extra(iz,is,j,4),W_M1(iz),v_M1(iz))
           dE = -(bQ-bQ_M1(iz,is,j,1))/(1.0d0+dtz*alp(iz)*eas(iz,is,j,2))
           dE = max(-0.1d0*E,min(0.1d0*E,dE))
           dF = -(bS-bQ_M1(iz,is,j,2))/(1.0d0+dtz*alp(iz)*(eas(iz,is,j,2)+eas(iz,is,j,3)))
           bQ_M1(iz,is,j,1) = bQ
           bQ_M1(iz,is,j,2) = bS
           q_M1(iz,is,j,1) = E+dE
           if (abs(q_M1(iz,is,j,2)+dF).lt.(1.0d0-1.0d-8)*X(iz)*(E+dE)) q_M1(iz,is,j,2) = q_M1(iz,is,j,2)+dF
           energy_nu(iz) = energy_nu(iz)+4.0d0*pi*dE
        enddo
     enddo
  enddo

  J_nu_M1 = twothirds*4.0d0*pi*sum(sum(L_M1(ghosts1+1:M1_imaxradii,:),2)*volume(ghosts1+1:M1_imaxradii))

end subroutine M1_angmom
