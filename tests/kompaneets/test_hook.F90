! C4-C9: the driver M1_Kompaneets with a stub EOS
program test_hook
  use GR1D_module
  use nulibtable
  use kompaneets_kernels
  use test_utils
  use omp_lib
  implicit none
  integer, parameter :: ng = ng12, ns = 3
  real*8, allocatable :: q0(:,:,:,:),qf0(:,:,:,:),src0(:,:),en0(:),q1(:,:,:,:),qf1(:,:,:,:),src1(:,:),en1(:)
  real*8 :: dts,dE,dF,w12(ng),h(ng-1),eint(ng-1),theta(ng-1),ecen(ng),Gam(ng-1),wn(ng-1),bedge(ng-1),f0(ng),f(ng)
  integer :: nopen,nlim
  real*8 :: nn,np,SA,J,worst(10),c(ng),numb,moved
  integer :: i,g,k,it,ierr,nth(3),m,ngood,nfree
  logical :: same,free

  call seed_rng()
  call grid12(w12,h,eint,theta,ecen)
  n1 = 60; ghosts1 = 4; M1_imaxradii = 50; number_species = ns; number_species_to_evolve = ns
  number_groups = ng; eoskey = 3; M1_testcase_number = 0; GR = .true.; v_order = -1; nt = 1
  EoS_rhomin = 1.0d3; EoS_rhomax = 1.0d16; EoS_tempmin = 0.01d0; EoS_tempmax = 200.0d0
  EoS_yemin = 0.01d0; EoS_yemax = 0.6d0
  allocate(nulibtable_energies(ng),nulibtable_etop(ng),nulibtable_ebottom(ng))
  nulibtable_energies = ecen*nulib_energy_gf
  nulibtable_etop = top12*nulib_energy_gf
  nulibtable_ebottom = bot12*nulib_energy_gf
  allocate(M1_moment_to_distro(ng),M1_moment_to_distro_inverse(ng))
  ! as in M1_init
  M1_moment_to_distro = (2.0d0*pi*hbarc_mevcm)**3/(clite*nulib_emissivity_gf/nulib_opacity_gf* &
       (top12-bot12)*mev_to_erg*(nulibtable_energies/nulib_energy_gf)**3)
  M1_moment_to_distro_inverse = 1.0d0/M1_moment_to_distro
  allocate(q_M1(n1,ns,ng,3),q_M1_fluid(n1,ns,ng,2),q_M1_extra(n1,ns,ng,4),M1_matter_source(n1,4))
  allocate(rho(n1),temp(n1),ye(n1),alp(n1),X(n1),W(n1),v(n1),v1(n1),energy_nu(n1),mom_nu(n1),press_nu(n1))
  allocate(Wp(n1),Wm(n1),vp(n1),vm(n1),W_M1(n1),W_M1p(n1),W_M1m(n1),v_M1(n1),v_M1p(n1),v_M1m(n1),gam_M1(n1),v_prev(n1))
  allocate(src_M1(n1,ns),dlngam_M1(n1)); src_M1 = 0.0d0
  allocate(q0,q1,mold=q_M1); allocate(qf0,qf1,mold=q_M1_fluid); allocate(src0,src1,mold=M1_matter_source)
  allocate(en0,en1,mold=energy_nu)
  dts = 5.0d-7*time_gf

  ! C6: w_j eps_j is proportional to the energy density at f = 1
  c = M1_moment_to_distro_inverse/(w12*ecen)
  call check("C6 number weights consistent with M1_moment_to_distro",maxval(c)/minval(c)-1.0d0,1.0d-13)

  call fill(0.3d0)
  call M1_frame(.false.)
  call M1_Kompaneets(dts)
  moved = maxval(abs(q_M1-q0)/abs(q0))
  call check_true("the driver changes the spectra",moved.gt.1.0d-3)

  worst = 0.0d0; ngood = 0
  do k=ghosts1+1,M1_imaxradii
     worst(1) = max(worst(1),abs(energy_nu(k)/(4.0d0*pi*sum(q_M1(k,:,:,1)))-1.0d0))
     worst(2) = max(worst(2),abs(mom_nu(k)-4.0d0*pi*sum(q_M1(k,:,:,2)))/(4.0d0*pi*sum(abs(q_M1(k,:,:,2)))))
     worst(3) = max(worst(3),abs(press_nu(k)/(4.0d0*pi*sum(q_M1(k,:,:,3)*q_M1(k,:,:,1))/X(k)**4)-1.0d0))
     dE = sum(q_M1(k,:,:,1)-q0(k,:,:,1)); dF = sum(q_M1(k,:,:,2)-q0(k,:,:,2))
     worst(4) = max(worst(4),abs((M1_matter_source(k,3)-src0(k,3))*dts+dE)/sum(q0(k,:,:,1)))
     worst(5) = max(worst(5),abs((M1_matter_source(k,2)-src0(k,2))*dts+dF/X(k))/sum(q0(k,:,:,1)))
     do i=1,ns
        ! number density in the lab frame, exact also where a safeguard acts
        numb = 0.0d0
        do g=1,ng
           numb = numb+(q_M1(k,i,g,1)-q0(k,i,g,1)-v(k)/X(k)*(q_M1(k,i,g,2)-q0(k,i,g,2)))/ecen(g)
        enddo
        ngood = ngood+1
        worst(6) = max(worst(6),abs(numb)/sum(q0(k,i,:,1)/ecen))
        do g=1,ng
           if (q_M1(k,i,g,1).le.0.0d0.or.abs(q_M1(k,i,g,2)).gt.X(k)*q_M1(k,i,g,1)*(1.0d0+1.0d-15)) worst(7) = 1.0d0
           J = W(k)**2*(q_M1(k,i,g,1)-2.0d0*v(k)/X(k)*q_M1(k,i,g,2)+q_M1(k,i,g,3)*(v(k)/X(k))**2*q_M1(k,i,g,1))
           worst(8) = max(worst(8),abs(q_M1_fluid(k,i,g,1)-J)/q_M1(k,i,g,1))
        enddo
     enddo
  enddo
  call check("C4 energy_nu is the sum over q_M1",worst(1),1.0d-13)
  call check("C4 mom_nu is the sum over q_M1",worst(2),1.0d-13)
  call check("C4 press_nu is the sum over q_M1",worst(3),1.0d-13)
  call check("C5 energy source = - change of the neutrino energy",worst(4),1.0d-13)
  call check("C5 momentum source = - change of the neutrino momentum",worst(5),1.0d-13)
  call check_true("C5 lepton source unchanged",all(M1_matter_source(:,4).eq.src0(:,4)))
  call check("number conserved in every zone and species",worst(6),1.0d-13)
  call check_true("  .. checked in all of them",ngood.eq.ns*(M1_imaxradii-ghosts1))
  call check("E > 0 and |F| <= X E",worst(7),0.0d0)
  call check("q_M1_fluid recomputed",worst(8),1.0d-13)

  ! C9: what must not be touched
  same = all(q_M1(1:ghosts1,:,:,:).eq.q0(1:ghosts1,:,:,:)).and. &
       all(q_M1(M1_imaxradii+1:,:,:,:).eq.q0(M1_imaxradii+1:,:,:,:)).and. &
       all(q_M1_fluid(M1_imaxradii+1:,:,:,:).eq.qf0(M1_imaxradii+1:,:,:,:)).and. &
       all(M1_matter_source(M1_imaxradii+1:,:).eq.src0(M1_imaxradii+1:,:)).and. &
       all(q_M1(:,:,:,3).eq.q0(:,:,:,3))
  call check_true("C9 ghosts, outer zones and Eddington factors untouched",same)
  number_species_to_evolve = 1
  call fill(0.3d0)
  call M1_frame(.false.)
  call M1_Kompaneets(dts)
  call check_true("C9 unevolved species untouched",all(q_M1(:,2:3,:,:).eq.q0(:,2:3,:,:)) &
       .and.any(q_M1(:,1,:,1).ne.q0(:,1,:,1)))
  number_species_to_evolve = ns

  ! C7: nux with g = 4 at 4 J is nue at J. At rest, also against a direct call of the kernels in cgs
  call fill(0.0d0)
  q_M1(:,3,:,:) = q_M1(:,1,:,:)
  q_M1(:,3,:,1:2) = 4.0d0*q_M1(:,1,:,1:2)
  q_M1_extra(:,3,:,:) = q_M1_extra(:,1,:,:)
  q_M1_fluid(:,3,:,:) = 4.0d0*q_M1_fluid(:,1,:,:)
  q0 = q_M1
  call M1_frame(.false.)
  call M1_Kompaneets(dts)
  worst = 0.0d0
  do k=ghosts1+1,M1_imaxradii
     worst(1) = max(worst(1),maxval(abs(q_M1(k,3,:,1)/(4.0d0*q_M1(k,1,:,1))-1.0d0)))
     f0 = q0(k,1,:,1)*M1_moment_to_distro
     call kom_nucleons(rho(k)/rho_gf,temp(k),ye(k),0.9d0*(1.0d0-ye(k)),0.9d0*ye(k),0,nn,np,SA)
     call kom_gamma(ng,eint,temp(k),nn,np,SA,kom_sigma0,2,Gam,wn)
     call kom_blocking(ng,f0,abs(q0(k,1,:,2))/(X(k)*q0(k,1,:,1)),q_M1_extra(k,1,:,4),SA,wn,bedge)
     call kom_implicit(ng,w12,h,theta,f0,temp(k),Gam,bedge,alp(k)*5.0d-7*time_gf/length_gf,f,it,ierr)
     ! relative to the group itself, but not for groups that the driver keeps from getting emptier (kom_empty)
     f = f/M1_moment_to_distro
     worst(2) = max(worst(2),maxval(abs(q_M1(k,1,:,1)-f)/max(f,1.0d-8*maxval(f))))
     if (any(q_M1(k,1,:,1).lt.0.999d0*min(q0(k,1,:,1),kom_empty*maxval(q0(k,1,:,1))))) worst(3) = worst(3)+1.0d0
  enddo
  call check("C7 nux at 4 J = 4 x nue at J",worst(1),1.0d-12)
  call check("C6 driver = kernels called in cgs units",worst(2),1.0d-9)
  call check("no group emptied below kom_empty of the largest",worst(3),0.0d0)

  ! C10: the same gas and the same neutrinos in the fluid frame, at rest and moving, with different alp and X,
  ! must exchange the same energy in the same proper time
  do m=1,3
     call boosted((/0.0d0,0.3d0,-0.3d0/),m)
  enddo
  call check("C10 J after the same proper time, v = 0.3 against 0",worst(4),1.0d-10)
  call check("C10 J after the same proper time, v = -0.3 against 0",worst(5),1.0d-10)
  call check("C10 heat given to the gas in its own frame",worst(6),1.0d-10)
  call check_true("C10 the spectra changed",worst(7).gt.1.0d-2)
  call check_true("C10 most zones do not need it",nfree.gt.100)

  ! rotating gas, with and without radial velocity, in the frame of M1_frame: in the gas frame it must be the same as at rest
  call rotating()
  call check("C11 rotation: change of J in the gas frame as at rest, vphi only",worst(1),1.0d-10)
  call check("C11 rotation: change of J in the gas frame as at rest, vphi and v",worst(6),1.0d-10)
  write(*,*) "spectra without and with the safeguard:",nopen,nlim
  call check_true("C11 rotation: enough spectra without the safeguard",nopen.gt.30)
  call check("C12 rotation: number conserved in every zone",worst(2),1.0d-13)
  call check("C12 rotation: energy given to the gas = energy lost by J",worst(3),1.0d-10)
  call check_true("C12 rotation: the spectra changed",worst(4).gt.1.0d-2)
  call check("C12 rotation: do_rotation without rotation changes nothing",worst(5),1.0d-13)

  ! C8: threads
  dts = 5.0d-7*time_gf
  nth = (/1,2,8/)
  do m=1,3
     call omp_set_num_threads(nth(m))
     call seed_rng()
     call fill(0.3d0)
     call M1_frame(.false.)
     call M1_Kompaneets(dts)
     if (m.eq.1) then
        q1 = q_M1; qf1 = q_M1_fluid; src1 = M1_matter_source; en1 = energy_nu
     else
        call check_true("C8 bit-identical to 1 thread",all(q1.eq.q_M1).and.all(qf1.eq.q_M1_fluid) &
             .and.all(src1.eq.M1_matter_source).and.all(en1.eq.energy_nu))
     endif
  enddo
  call finish()

contains

  subroutine rotating()
    ! runs 1-4: at rest, vphi = 0.7, at rest with do_rotation on, vphi = 0.7 with v. Same J, H/J and proper time
    real*8 :: dJ1(60,ns,ng), Jo, h, fs(ng), tau, vr, Wr, P, dJ(ng)
    integer :: m, kz, i, g
    logical :: free
    worst = 0.0d0; nopen = 0; nlim = 0
    tau = 5.0d-7*time_gf
    GR = .true.
    do m=1,4
       call seed_rng()
       do_rotation = m.gt.1
       do kz=1,n1
          rho(kz) = rndlog(1.0d10,1.0d14)*rho_gf; temp(kz) = rndlog(2.0d0,20.0d0); ye(kz) = rnd(0.05d0,0.5d0)
          X(kz) = 1.2d0; v(kz) = 0.0d0; vr = 0.0d0
          W(kz) = 1.0d0
          if (m.eq.2.or.m.eq.4) W(kz) = 1.0d0/sqrt(1.0d0-2.0d0/3.0d0*0.49d0)
          if (m.eq.4) then
             vr = 0.3d0*sin(1.0d0*kz)
             v(kz) = vr/W(kz)                 ! W is still the gamma of vphi alone
             W(kz) = W(kz)/sqrt(1.0d0-vr**2)
          endif
          alp(kz) = tau*W(kz)/dts             ! the same proper time in every run
          Wp(kz) = W(kz); Wm(kz) = W(kz); vp(kz) = v(kz); vm(kz) = v(kz)
          Wr = 1.0d0/sqrt(1.0d0-vr**2)
          do i=1,ns
             call random_spectrum(ecen,fs)
             do g=1,ng
                Jo = max(1.0d-12,0.7d0*fs(g))*M1_moment_to_distro_inverse(g)*merge(4.0d0,1.0d0,i.eq.3)
                h = 0.25d0*rnd(-1.0d0,1.0d0)
                q_M1(kz,i,g,1) = Wr**2*Jo*(1.0d0+2.0d0*vr*h+vr**2/3.0d0)
                q_M1(kz,i,g,2) = X(kz)*Wr**2*Jo*((1.0d0+vr**2)*h+vr*4.0d0/3.0d0)
                P = Wr**2*Jo*(vr**2+2.0d0*vr*h+1.0d0/3.0d0)
                q_M1(kz,i,g,3) = X(kz)**2*P/q_M1(kz,i,g,1)
                q_M1_extra(kz,i,g,1:3) = 0.0d0
                q_M1_extra(kz,i,g,4) = 1.0d0/3.0d0
                q_M1_fluid(kz,i,g,1) = Jo
                q_M1_fluid(kz,i,g,2) = Wr*h*Jo/X(kz)
             enddo
          enddo
       enddo
       v1 = v
       q0 = q_M1; qf0 = q_M1_fluid
       M1_matter_source = 0.0d0; energy_nu = 0.0d0; mom_nu = 0.0d0; press_nu = 0.0d0
       call M1_frame(.false.)
       call M1_Kompaneets(dts)
       do kz=ghosts1+1,M1_imaxradii
          P = 0.0d0
          do i=1,ns
             ! exact at fixed H: dJ = dE - v dF/X, v the radial velocity seen by the rotating observer
             dJ = q_M1(kz,i,:,1)-q0(kz,i,:,1)-v_M1(kz)*(q_M1(kz,i,:,2)-q0(kz,i,:,2))/X(kz)
             P = P+sum(dJ)
             if (m.eq.1) dJ1(kz,i,:) = dJ
             if (m.eq.2) worst(1) = max(worst(1),maxval(abs(dJ-dJ1(kz,i,:)))/maxval(qf0(kz,i,:,1)))
             if (m.eq.3) worst(5) = max(worst(5),maxval(abs(dJ-dJ1(kz,i,:)))/maxval(qf0(kz,i,:,1)))
             if (m.eq.4) then
                ! dF = X v dE: no group had the safeguard against |F| > X E, which changes J (tests C3)
                free = all(abs(q_M1(kz,i,:,2)-q0(kz,i,:,2)-X(kz)*v_M1(kz)*(q_M1(kz,i,:,1)-q0(kz,i,:,1))).le. &
                     1.0d-12*(q_M1(kz,i,:,1)+q0(kz,i,:,1)))
                if (free) then
                   nopen = nopen+1
                   worst(6) = max(worst(6),maxval(abs(dJ-dJ1(kz,i,:)))/maxval(qf0(kz,i,:,1)))
                else
                   nlim = nlim+1
                endif
             endif
             worst(2) = max(worst(2),abs(sum(dJ/ecen))/sum(q0(kz,i,:,1)/ecen))
             worst(4) = max(worst(4),maxval(abs(dJ/qf0(kz,i,:,1))))
          enddo
          ! M1_conservativeupdate: energy dts*source(3)/gam, radial momentum dts*source(2). Heat = W (dE - v dS), and the
          ! volume at rest is W times that in the lab
          h = dts*(M1_matter_source(kz,3)/gam_M1(kz)-v(kz)*M1_matter_source(kz,2))
          worst(3) = max(worst(3),abs(h+P)/sum(qf0(kz,:,:,1)))
       enddo
    enddo
    do_rotation = .false.
  end subroutine rotating

  subroutine boosted(vv, m)
    ! state m: velocity vv(m) for a fixed state in the fluid frame. J1, heat1: result of the gas at rest
    real*8, intent(in) :: vv(3)
    integer, intent(in) :: m
    real*8, save :: J1(60,ns,ng), heat1(60)
    real*8 :: J, H, K, p, Lw, tau, fs(ng), Jn(ns,ng), Jo(ns,ng), heat
    integer :: kz, i, g
    call seed_rng()
    tau = 5.0d-7*time_gf                       ! proper time
    if (m.eq.1) worst = 0.0d0
    if (m.eq.1) nfree = 0
    do kz=1,n1
       rho(kz) = rndlog(1.0d10,1.0d14)*rho_gf; temp(kz) = rndlog(2.0d0,20.0d0); ye(kz) = rnd(0.05d0,0.5d0)
       v(kz) = vv(m); W(kz) = 1.0d0/sqrt(1.0d0-vv(m)**2)
       X(kz) = 1.0d0+0.15d0*(m-1); alp(kz) = 1.0d0-0.15d0*(m-1)
       ! one time step for all zones: v, X and alp are the same in all of them
       dts = tau*W(kz)/alp(kz)
       do i=1,ns
          call random_spectrum(ecen,fs)
          do g=1,ng
             J = max(1.0d-12,0.7d0*fs(g))*M1_moment_to_distro_inverse(g)*merge(4.0d0,1.0d0,i.eq.3)
             H = 0.25d0*rnd(-1.0d0,1.0d0)*J
             K = J*(1.0d0/3.0d0+0.1d0*(H/J)**2)
             Lw = W(kz)**2
             q_M1(kz,i,g,1) = Lw*(J+2.0d0*v(kz)*H+v(kz)**2*K)
             q_M1(kz,i,g,2) = X(kz)*Lw*((1.0d0+v(kz)**2)*H+v(kz)*(J+K))
             p = Lw*(v(kz)**2*J+2.0d0*v(kz)*H+K)/q_M1(kz,i,g,1)
             q_M1(kz,i,g,3) = X(kz)**2*p
             q_M1_extra(kz,i,g,1:3) = 0.0d0
             q_M1_extra(kz,i,g,4) = K/J
             q_M1_fluid(kz,i,g,1) = J
             q_M1_fluid(kz,i,g,2) = W(kz)*H/X(kz)
          enddo
       enddo
    enddo
    v1 = v
    q0 = q_M1; qf0 = q_M1_fluid
    M1_matter_source = 0.0d0; energy_nu = 0.0d0; mom_nu = 0.0d0; press_nu = 0.0d0
    call M1_frame(.false.)
    call M1_Kompaneets(dts)
    do kz=ghosts1+1,M1_imaxradii
       ! E - v F/X = J + v H, and an isotropic source leaves H as it was
       Jo = qf0(kz,:,:,1)
       Jn = q_M1(kz,:,:,1)-v(kz)*q_M1(kz,:,:,2)/X(kz)-v(kz)*qf0(kz,:,:,2)*X(kz)/W(kz)
       ! energy given to the gas in its frame per proper time: W (S_E - v S_F), and dts = tau W/alp
       heat = (M1_matter_source(kz,3)-v(kz)*M1_matter_source(kz,2))*dts
       if (m.eq.1) then
          J1(kz,:,:) = Jn; heat1(kz) = heat
          worst(7) = max(worst(7),maxval(abs(Jn/Jo-1.0d0)))
       else
          same = .true.
          do i=1,ns
             ! not where the safeguard acts: |F| > X E for J*, H and the old K, i.e. J* < |H| (1-|v|) + |v| K
             free = all(J1(kz,i,:).gt.1.3d0*abs(qf0(kz,i,:,2))*X(kz)/W(kz)+0.45d0*abs(v(kz))*Jo(i,:))
             if (free) then
                worst(m+2) = max(worst(m+2),maxval(abs(Jn(i,:)-J1(kz,i,:)))/maxval(J1(kz,i,:)))
                nfree = nfree+1
             else
                same = .false.
             endif
          enddo
          if (same) worst(6) = max(worst(6),abs(heat-heat1(kz))/sum(Jo))
       endif
    enddo
  end subroutine boosted

  subroutine fill(vmax)      ! random but consistent state, saved in q0, qf0, src0, en0
    real*8, intent(in) :: vmax
    real*8 :: E, ff, fluid1, fs(ng), hh
    integer :: k, i, g
    do k=1,n1
       rho(k) = rndlog(1.0d9,3.0d14)*rho_gf
       temp(k) = rndlog(1.0d0,30.0d0)
       ye(k) = rnd(0.05d0,0.5d0)
       alp(k) = rnd(0.6d0,1.0d0)
       X(k) = 1.3d0
       v(k) = rnd(-vmax,vmax)
       v1(k) = v(k)
       W(k) = 1.0d0/sqrt(1.0d0-v(k)**2)
       do i=1,ns
          call random_spectrum(ecen,fs)
          do g=1,ng
             ! lab-frame moments of an occupation fs, times 4 for nux
             hh = (1.0d0-min(1.0d0,fs(g)))/(1.0d0+rho(k)/rho_gf/1.0d11)*0.9d0
             ff = hh*rnd(-1.0d0,1.0d0)
             E = max(1.0d-60,0.8d0*fs(g))*M1_moment_to_distro_inverse(g)*merge(4.0d0,1.0d0,i.eq.3)
             q_M1(k,i,g,1) = E
             q_M1(k,i,g,2) = ff*X(k)*E
             q_M1_extra(k,i,g,1:3) = 0.0d0
             q_M1_extra(k,i,g,4) = 1.0d0/3.0d0+2.0d0/3.0d0*ff**2
             q_M1(k,i,g,3) = X(k)**2*q_M1_extra(k,i,g,4)
             fluid1 = W(k)**2*(E-2.0d0*v(k)*ff*E+q_M1(k,i,g,3)*(v(k)/X(k))**2*E)
             q_M1_fluid(k,i,g,1) = fluid1
             q_M1_fluid(k,i,g,2) = ff*E/X(k)
          enddo
       enddo
       do i=1,4
          M1_matter_source(k,i) = rnd(-1.0d0,1.0d0)*1.0d-3*sum(q_M1(k,:,:,1))/dts
       enddo
       energy_nu(k) = 4.0d0*pi*sum(q_M1(k,:,:,1))
       mom_nu(k) = 4.0d0*pi*sum(q_M1(k,:,:,2))
       press_nu(k) = 4.0d0*pi*sum(q_M1(k,:,:,3)*q_M1(k,:,:,1))/X(k)**4
    enddo
    q0 = q_M1; qf0 = q_M1_fluid; src0 = M1_matter_source; en0 = energy_nu
  end subroutine fill

end program test_hook
