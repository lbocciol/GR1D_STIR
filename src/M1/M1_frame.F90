!-*-f90-*-
! Frame of the M1 moments with rotation.
!
! The hydro has 1/W^2 = 1 - v^2 - 2/3 vphi^2 with the radial velocity v. All M1 formulas need W^2 (1-v^2) = 1, so with
! rotation W and v do not fit together: emission and absorption would change J too fast by a^2, heat the gas too much by a
! and slow the flux too much by a^2, a = W^2 (1-v^2). M1 therefore evolves the moments seen by an observer who
! moves with vphi but not with v. For this observer the gas moves only radially:
!    W_M1 = sqrt(1 + W^2 v^2),   v_M1 = gam v,   gam_M1 = W/W_M1,   W_M1^2 (1-v_M1^2) = 1
! The observer's clock is slow by gam: a zone advances by dt/gam (flux, energy coupling and interactions). Conserved per
! coordinate volume are gam E and gam F. The gas gets leptons and radial momentum of the full dt, energy over gam:
! at fixed angular momentum this is the exact heat in its rest frame.
! energy_nu, mom_nu and press_nu for the metric are the plain sums: without M1_angmom.F90 the gas keeps the angular momentum of the
! neutrinos and loses exactly the change of E, so with E the total energy is conserved. M1_angmom adds their rotational energy.
! Angular momentum of the neutrinos and the shift of their energies with rotation: M1_angmom.F90.
! Without rotation: W_M1 = W, v_M1 = v, gam_M1 = 1.

subroutine M1_frame(keep_number)

  ! keep_number: q_M1 is that of the last gam_M1. gam E and gam F stay the same when gam changes, so that no neutrinos
  ! appear or vanish

  use GR1D_module
  implicit none
  logical, intent(in) :: keep_number
  real*8 :: gam_old(n1)
  integer :: iz

  if (do_rotation.and.GR) then
     gam_old = gam_M1
     W_M1 = sqrt(1.0d0+(W*v)**2)
     gam_M1 = W/W_M1
     v_M1 = gam_M1*v
     W_M1p = sqrt(1.0d0+(Wp*vp)**2)
     v_M1p = Wp*vp/W_M1p
     W_M1m = sqrt(1.0d0+(Wm*vm)**2)
     v_M1m = Wm*vm/W_M1m
     if (keep_number.and.do_M1) then
        do iz=1,n1
           q_M1(iz,:,:,1:2) = q_M1(iz,:,:,1:2)*(gam_old(iz)/gam_M1(iz))
        enddo
        if (M1_carry_j) then
           ! the volume at rest grows with gam along the rotation: the neutrinos do the work Pphi dln(gam). The shift between
           ! groups follows in M1_explicitterms
           do iz=ghosts1+1,M1_imaxradii
              q_M1(iz,:,:,1) = q_M1(iz,:,:,1)*(1.0d0-0.5d0*(1.0d0-q_M1(iz,:,:,3)/X(iz)**2)*log(gam_M1(iz)/gam_old(iz)))
              dlngam_M1(iz) = dlngam_M1(iz)+log(gam_M1(iz)/gam_old(iz))
           enddo
        endif
     endif
  else
     W_M1 = W
     v_M1 = v
     W_M1p = Wp
     v_M1p = vp
     W_M1m = Wm
     v_M1m = vm
     gam_M1 = 1.0d0
  endif

end subroutine M1_frame

! ******************************************************************

subroutine M1_convert_old_restart

  ! Restart files written before M1_frame existed hold E and F of the mixed W and v. J (which was in equilibrium with
  ! the gas) and the comoving flux are kept, E, F and the pressure are made from them. Exact without rotation.
  ! After M1_frame.

  use GR1D_module
  implicit none
  real*8 :: E,F,P,J,Jr,H,K,Wr2,vr
  integer :: iz,i,g

  v_prev = v_prev*gam_M1
  energy_nu = 0.0d0
  mom_nu = 0.0d0
  press_nu = 0.0d0
  do iz=1,n1
     Wr2 = W_M1(iz)**2
     vr = v_M1(iz)
     do g=1,number_groups
        do i=1,number_species
           E = q_M1(iz,i,g,1)
           F = q_M1(iz,i,g,2)/X(iz)
           P = q_M1(iz,i,g,3)*E/X(iz)**2
           J = W(iz)**2*(E-2.0d0*v(iz)*F+v(iz)**2*P)
           Jr = Wr2*(E-2.0d0*vr*F+vr**2*P)
           if (gam_M1(iz).gt.1.0d0+1.0d-12.and.J.gt.0.0d0.and.Jr.gt.0.0d0) then
              H = Wr2*((1.0d0+vr**2)*F-vr*(E+P))
              K = Wr2*(vr**2*E-2.0d0*vr*F+P)*J/Jr
              H = max(-J,min(J,H))
              E = Wr2*(J+2.0d0*vr*H+vr**2*K)
              F = Wr2*((1.0d0+vr**2)*H+vr*(J+K))
              F = max(-(1.0d0-1.0d-8)*E,min((1.0d0-1.0d-8)*E,F))
              P = Wr2*(vr**2*J+2.0d0*vr*H+K)
              q_M1(iz,i,g,1) = E
              q_M1(iz,i,g,2) = F*X(iz)
              q_M1(iz,i,g,3) = P*X(iz)**2/E
              q_M1_fluid(iz,i,g,1) = J
              q_M1_fluid(iz,i,g,2) = W_M1(iz)*H/X(iz)
           endif
           ! all species: number_species_to_evolve is still that of the first phase here. Species not evolved have E = 1e-100
           if (iz.gt.ghosts1.and.iz.le.M1_imaxradii) then
              energy_nu(iz) = energy_nu(iz)+4.0d0*pi*E
              mom_nu(iz) = mom_nu(iz)+4.0d0*pi*F*X(iz)
              press_nu(iz) = press_nu(iz)+4.0d0*pi*P/X(iz)**2
           endif
        enddo
     enddo
  enddo
  write(*,*) "Restart: M1 moments converted to the frame that rotates with the gas (see M1_frame.F90), largest gamma", &
       maxval(gam_M1)

end subroutine M1_convert_old_restart
