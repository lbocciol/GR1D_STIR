! The real M1 routines on the rotating sphere of sphere_setup.h, flat space, gas at rest except for the rotation, against mc_sphere.
! LAW 4 and 5: opaque gas, rigid rotation everywhere (SPEED at r = 80), temperature T0 gam(r) or T0. In thermal equilibrium T/gam is constant:
! with law 4 there must be no flux. Printed: F/E between r = 20 and 60 over 4/(3 kappa) dln(gam)/dr, the flux that T0 alone would give.
! LAW 9: frozen star, SPEED and ZONES are ignored, EXPONENT is the time in km after which it stops at the latest. Environment: STAR_PROFILE from
! profile_from_dump.py, STAR_SPECIES as in mc_star.c, STAR_R radius in km where the flux is measured (default 300).
!   test_sphere LAW SPEED EXPONENT LEVEL ZONES [FILE [FILE2]]     LEVEL 0: old M1 (W with v alone), 1: M1_frame only, 2: with M1_angmom,
!   3: level 2 without the shear term, to compare with shibata_lab.py
! Environment: SPHERE_GROUPS (default 18, always the same energy range), SPHERE_TAU (factor on the opacities, default 1),
! SPHERE_FLOOR (default 0): lowest sixth of the groups at least this fraction of the next group. The energy shift of GR1D takes from a group in
! proportion to the next one and stops the run when a group that is practically empty (transparent, strong blueshift) would become negative
module nulibtable
  implicit none
  real*8, allocatable :: nulibtable_energies(:),nulibtable_etop(:),nulibtable_ebottom(:),nulibtable_inv_energies(:)
  real*8, allocatable :: nulibtable_ewidths(:),nulibtable_logenergies(:),nulibtable_logetop(:),nulibtable_logebottom(:)
end module nulibtable

program test_sphere
  use GR1D_module
  use nulibtable
  implicit none
  integer :: ng
  real*8, external :: kabs_f,kscat_f,planck_f,omega_f
  real*8 :: sp,ex,dr,r,e,b,ka,ks,de,Ln,Le,Lj,tq,Jnu,Jnu0,Jesc0,Lold,rmax,dtc,bal,balmax,Jg,tau,flr
  integer :: law,level,nz,k,j,m,it,nstep
  character(200) :: a
  real*8, allocatable :: prof(:,:),star(:,:),buf(:)
  real*8 :: rst,L0,L1,Fp,s1
  real*8, external :: M1_phi_transport
  integer :: ns,isp,u
  logical :: hist

  call get_command_argument(1,a); read(a,*) law
  call get_command_argument(2,a); read(a,*) sp
  call get_command_argument(3,a); read(a,*) ex
  call get_command_argument(4,a); read(a,*) level
  call get_command_argument(5,a); read(a,*) nz
  ng = 18; tau = 1.0d0
  call get_environment_variable("SPHERE_GROUPS",a); if (len_trim(a).gt.0) read(a,*) ng
  call get_environment_variable("SPHERE_TAU",a); if (len_trim(a).gt.0) read(a,*) tau
  call settau_f(tau)
  flr = 0.0d0
  call get_environment_variable("SPHERE_FLOOR",a); if (len_trim(a).gt.0) read(a,*) flr
  ghosts1 = 4; n1 = nz+2*ghosts1; number_species = 1; number_groups = ng; number_eas = 3
  isp = 0; rst = 300.0d0
  if (law.eq.9) then
     call get_environment_variable("STAR_SPECIES",a); if (len_trim(a).gt.0) read(a,*) isp
     call get_environment_variable("STAR_R",a); if (len_trim(a).gt.0) read(a,*) rst
     call get_environment_variable("STAR_PROFILE",a)
     open(newunit=u,file=a,status="old"); read(u,*) nz,ng,ns
     n1 = nz+2*ghosts1; number_groups = ng
  endif
  M1_imaxradii = nz+ghosts1
  call initialize_vars_wrap()
  GR = .true.; v_order = -1; do_effectivepotential = .false.; M1_testcase_number = 0; do_M1 = .true.
  include_epannihil_kernels = .false.; include_Ielectron_imp = .false.; include_Ielectron_exp = .false.
  include_energycoupling_imp = .false.; include_energycoupling_exp = .true.
  M1closure = 'ME'; M1_reconstruction_method = 'tvd'; number_species_to_evolve = 1; geometry = 2
  do_rotation = .true.; M1_carry_j = level.ge.2; M1_rotation_shear = level.ne.3; nt = 1; time = 1.0d0

  allocate(nulibtable_energies(ng),nulibtable_etop(ng),nulibtable_ebottom(ng),nulibtable_inv_energies(ng))
  allocate(nulibtable_ewidths(ng),nulibtable_logenergies(ng),nulibtable_logetop(ng),nulibtable_logebottom(ng))
  do j=1,ng                                        ! for 18 groups: 2 MeV wide at the bottom, then growing by 1.23
     nulibtable_ebottom(j) = edge(18.0d0*(j-1)/ng)
     nulibtable_etop(j) = edge(18.0d0*j/ng)
     nulibtable_ewidths(j) = nulibtable_etop(j)-nulibtable_ebottom(j)
  enddo
  if (law.eq.9) then
     read(u,*) nulibtable_energies; read(u,*) nulibtable_ebottom; read(u,*) nulibtable_etop
     nulibtable_ewidths = nulibtable_etop-nulibtable_ebottom
     allocate(star(10+ns+4*ns*ng,nz)); read(u,*) star; close(u)
  endif
  nulibtable_energies = 0.5d0*(nulibtable_etop+nulibtable_ebottom); nulibtable_inv_energies = 1.0d0/nulibtable_energies
  nulibtable_logenergies = log(nulibtable_energies); nulibtable_logetop = log(nulibtable_etop)
  M1_moment_to_distro(:) = 1.0d0/(nulibtable_energies**3*nulibtable_ewidths)

  rmax = 80.0d0; dr = rmax/nz
  if (law.lt.9) then
  do k=1,n1
     x1i(k) = (k-ghosts1-1)*dr; x1(k) = x1i(k)+0.5d0*dr
     volume(k) = 4.0d0*pi/3.0d0*((x1i(k)+dr)**3-x1i(k)**3)
     r = abs(x1(k))
     vphi(k) = omega_f(law,sp,r)*x1(k)
     if (law.ge.4) vphi(k) = sp/80.0d0*x1(k)
     W(k) = 1.0d0/sqrt(1.0d0-twothirds*vphi(k)**2)
     if (law.ge.4) then
        e = 5.0d0
        if (law.eq.4) e = 5.0d0*W(k)                ! at rest except for the rotation: W = gam
        eas(k,1,:,2) = ex; eas(k,1,:,3) = 0.0d0
        do j=1,ng
           eas(k,1,j,1) = 0.0d0; de = nulibtable_ewidths(j)/40.0d0
           do m=1,40
              b = nulibtable_ebottom(j)+(m-0.5d0)*de
              eas(k,1,j,1) = eas(k,1,j,1)+ex*b**3/(exp(b/e)+1.0d0)/1.0d4*de
           enddo
        enddo
        cycle
     endif
     do j=1,ng                                     ! group averages with 40 points
        ka = 0.0d0; ks = 0.0d0; b = 0.0d0; eas(k,1,j,1) = 0.0d0; de = nulibtable_ewidths(j)/40.0d0
        do m=1,40
           e = nulibtable_ebottom(j)+(m-0.5d0)*de
           b = b+planck_f(e)*de; ka = ka+kabs_f(r,e,ex)*planck_f(e)*de; ks = ks+kscat_f(r,e,ex)*planck_f(e)*de
        enddo
        eas(k,1,j,1) = ka; eas(k,1,j,2) = ka/b; eas(k,1,j,3) = ks/b
     enddo
  enddo
  v = 0.0d0; vp = 0.0d0; vm = 0.0d0; v1 = 0.0d0; v1p = 0.0d0; v1m = 0.0d0; v_prev = 0.0d0; Wp = 1.0d0; Wm = 1.0d0
  X = 1.0d0; Xp = 1.0d0; Xm = 1.0d0; alp = 1.0d0; alpp = 1.0d0; alpm = 1.0d0; mgrav = 0.0d0; dphidr = 0.0d0
  rho = 1.0d-60; press = 0.0d0; eps = 0.0d0
  else
     call frozen_star
  endif
  q_M1(:,:,:,1) = 1.0d-20; q_M1(:,:,:,2) = 0.0d0; q_M1(:,:,:,3) = 1.0d0/3.0d0; q_M1_extra = 1.0d0/3.0d0
  if (law.eq.9) then
     do k=ghosts1+1,ghosts1+nz
        do j=1,ng
           m = 10+ns+2*ns*ng+isp*ng+j
           q_M1(k,1,j,1) = max(star(m,k-ghosts1),1.0d-20); q_M1(k,1,j,2) = X(k)*star(m+ns*ng,k-ghosts1)
        enddo
     enddo
  endif
  ies_sourceterm = 0.0d0; epannihil_sourceterm = 0.0d0
  call M1_frame(.false.)
  if (level.eq.0) then
     W_M1 = W; v_M1 = v; gam_M1 = 1.0d0; W_M1p = Wp; W_M1m = Wm; v_M1p = vp; v_M1m = vm
  endif
  v_prev = v_M1
  L_M1 = 0.0d0; J_escaped_M1 = 0.0d0; dlngam_M1 = 0.0d0
  if (law.eq.9) then
     if (M1_carry_j) call M1_angmom_corotate
     call star_run
     stop
  endif

  allocate(prof(n1,2)); prof = 0.0d0
  hist = command_argument_count().ge.7
  if (hist) then
     call get_command_argument(7,a)
     open(11,file=a)
  endif
  dtc = 0.4d0*dr; nstep = int(3000.0d0/dtc); Lold = 0.0d0; Jg = 0.0d0; balmax = 0.0d0; Le = 0.0d0; Ln = 0.0d0; Lj = 0.0d0
  do it=1,nstep
     if (flr.gt.0.0d0) then
        do j=max(1,ng/6),1,-1
           q_M1(:,1,j,1) = max(q_M1(:,1,j,1),flr*q_M1(:,1,j+1,1))
        enddo
     endif
     q_M1_old = q_M1
     M1_matter_source = 0.0d0
     call M1_reconstruct
     call M1_closure
     call M1_rotation_shift
     call M1_explicitterms(dtc,1.0d0)
     B_M1 = -flux_M1; C_M1 = -flux_M1_energy; D_M1 = flux_M1_scatter
     call M1_implicitstep(dtc,1.0d0)
     Jesc0 = J_escaped_M1; Jnu0 = twothirds*4.0d0*pi*sum(L_M1(:,1)*x1**2*4.0d0*pi*dr)
     call M1_angmom(dtc)
     if (level.ge.2) then                          ! angular momentum: neutrinos + escaped + gas
        Jnu = twothirds*4.0d0*pi*sum(L_M1(:,1)*x1**2*4.0d0*pi*dr)
        tq = twothirds*4.0d0*pi*dtc*sum(torque_M1*x1**2*4.0d0*pi*dr); Jg = Jg+tq
        balmax = max(balmax,abs(Jnu+J_escaped_M1+Jg))
     endif
     if (hist.and.it*dtc.lt.400.0d0) then           ! luminosity at r = 70 with time, the source is switched on at t = 0
        k = ghosts1+nint(70.0d0/dr); write(11,'(1p,2e16.7)') it*dtc,(4.0d0*pi*x1(k))**2*sum(q_M1(k,1,:,2))
     endif
     ! averages over the last 1000, and over the 1000 before
     m = nstep-nint(1000.0d0/dtc)
     if (it.gt.m) then
        prof(:,1) = prof(:,1)+sum(q_M1(:,1,:,1),2)/(nstep-m); prof(:,2) = prof(:,2)+sum(q_M1(:,1,:,2),2)/(nstep-m)
        k = nz-4; e = (4.0d0*pi*x1(k))**2/(nstep-m)
        Le = Le+e*sum(q_M1(k,1,:,2)); Ln = Ln+e*sum(q_M1(k,1,:,2)*nulibtable_inv_energies); Lj = Lj+(J_escaped_M1-Jesc0)/dtc/(nstep-m)
     else if (it.gt.2*m-nstep) then
        k = nz-4; Lold = Lold+(4.0d0*pi*x1(k))**2/(nstep-m)*sum(q_M1(k,1,:,2))
     endif
  enddo
  if (command_argument_count().ge.6) then       ! profiles: r, E, F of the rotating observer (averages over the last
                                                ! 1000), L_M1, E and F of the last step
     call get_command_argument(6,a)
     open(10,file=a)
     do k=ghosts1+1,M1_imaxradii
        write(10,'(1p,6e16.7)') x1(k),prof(k,1:2),L_M1(k,1),sum(q_M1(k,1,:,1)),sum(q_M1(k,1,:,2))
     enddo
     close(10)
  endif
  if (law.ge.4) then
     e = 0.0d0; b = 0.0d0; m = 0
     do k=ghosts1+1,M1_imaxradii
        if (x1(k).lt.20.0d0.or.x1(k).gt.60.0d0) cycle
        m = m+1
        e = e+sum(q_M1(k,1,:,2))/sum(q_M1(k,1,:,1))/(4.0d0/(3.0d0*ex)*(gam_M1(k)*vphi(k))**2*twothirds/x1(k))
     enddo
     write(*,'(a,i2,a,f5.2,a,f7.2,a,i2,a,i4,a,f9.4)') "M1 law",law," speed",sp," opacity",ex," level",level," zones",nz, &
          ": flux over that of constant T",e/m
     stop
  endif
  write(*,'(a,i2,a,f5.2,a,f3.0,a,i2,a,i4,a,1p,e13.6,a,e13.6,a,0p,f9.5,a,1p,e12.5,a,2e9.1)') "M1 law",law," speed",sp," exponent",ex, &
       " level",level," zones",nz,": number",Ln,"  energy",Le,"  mean energy",Le/Ln,"  J",Lj, &
       "  change of L in the last 1000, J balance",Le/Lold-1.0d0,balmax/max(J_escaped_M1,1.0d-30)

contains
  subroutine frozen_star
    ! geometry, metric and gas from the file. dX/dt = 0 although the gas moves: density of energy and momentum zero, pressure -p0
    implicit none
    integer :: kk
    real*8 :: wg,p0
    do k=1,nz
       kk = k+ghosts1
       x1i(kk) = star(1,k); x1i(kk+1) = star(2,k); x1(kk) = star(3,k)
       alp(kk) = star(4,k); X(kk) = star(5,k); v(kk) = star(6,k); vphi(kk) = star(7,k); dphidr(kk) = star(10,k)
       p0 = star(9,k); rho(kk) = 1.0d-30; press(kk) = -p0; eps(kk) = p0/rho(kk)
    enddo
    do k=1,ghosts1                                  ! mirror at the origin, zones as the last one outside
       kk = 2*ghosts1+1-k
       x1(k) = -x1(kk); x1i(k) = -x1i(kk+1); alp(k) = alp(kk); X(k) = X(kk); v(k) = -v(kk); vphi(k) = -vphi(kk)
       dphidr(k) = -dphidr(kk); rho(k) = rho(kk); press(k) = press(kk); eps(k) = eps(kk)
       kk = nz+ghosts1+k
       x1i(kk) = x1i(nz+ghosts1+1)+(k-1)*(x1i(nz+ghosts1+1)-x1i(nz+ghosts1)); x1(kk) = x1(nz+ghosts1)+k*(x1i(nz+ghosts1+1)-x1i(nz+ghosts1))
       alp(kk) = alp(nz+ghosts1); X(kk) = X(nz+ghosts1); v(kk) = v(nz+ghosts1); vphi(kk) = vphi(nz+ghosts1)
       dphidr(kk) = 0.0d0; rho(kk) = 1.0d-30; press(kk) = 0.0d0; eps(kk) = 0.0d0
    enddo
    mgrav = 0.5d0*x1*(1.0d0-1.0d0/X**2); W = 1.0d0/sqrt(1.0d0-v**2-twothirds*vphi**2)
    v1 = v; v1p = 0.0d0; v1m = 0.0d0
    do k=1,n1-1
       wg = (x1i(k+1)-x1(k))/(x1(k+1)-x1(k))
       alpp(k) = exp((1.0d0-wg)*log(alp(k))+wg*log(alp(k+1))); Xp(k) = (1.0d0-wg)*X(k)+wg*X(k+1)
       vp(k) = (1.0d0-wg)*v(k)+wg*v(k+1); p0 = (1.0d0-wg)*vphi(k)+wg*vphi(k+1); Wp(k) = 1.0d0/sqrt(1.0d0-vp(k)**2-twothirds*p0**2)
       alpm(k+1) = alpp(k); Xm(k+1) = Xp(k); vm(k+1) = vp(k); Wm(k+1) = Wp(k)
    enddo
    alpp(n1) = alp(n1); Xp(n1) = X(n1); vp(n1) = v(n1); Wp(n1) = W(n1); alpm(1) = alp(1); Xm(1) = X(1); vm(1) = v(1); Wm(1) = W(1)
    do k=ghosts1+1,ghosts1+nz
       volume(k) = 4.0d0*pi/3.0d0*(x1i(k+1)**3-x1i(k)**3)
       do j=1,ng
          m = 10+ns+isp*ng+j; b = nulibtable_energies(j)
          eas(k,1,j,2) = star(m,k-ghosts1); eas(k,1,j,3) = star(m+ns*ng,k-ghosts1)
          eas(k,1,j,1) = eas(k,1,j,2)*b**3/(exp(min(600.0d0,b/star(8,k-ghosts1)-star(11+isp,k-ghosts1)))+1.0d0)/1.0d4*nulibtable_ewidths(j)
       enddo
    enddo
  end subroutine frozen_star

  subroutine star_run
    ! until the luminosity at STAR_R changes by less than 1e-6 per 100 km, averages over 100 km. Output as mc_star: number, energy at infinity, J
    implicit none
    integer :: ko,ia
    real*8 :: t,tav
    dtc = 0.4d0*minval(x1i(ghosts1+2:ghosts1+nz+1)-x1i(ghosts1+1:ghosts1+nz))
    ko = ghosts1+1
    do while (x1(ko).lt.rst)
       ko = ko+1
    enddo
    ia = max(1,nint(100.0d0/dtc)); t = 0.0d0; L0 = 1.0d99; it = 0
    do
       L1 = 0.0d0; LN = 0.0d0; LJ = J_escaped_M1; tav = 0.0d0
       do m=1,ia
          it = it+1; t = t+dtc; tav = tav+dtc
          if (flr.gt.0.0d0) then
             do j=max(1,ng/6),1,-1
                q_M1(:,1,j,1) = max(q_M1(:,1,j,1),flr*q_M1(:,1,j+1,1))
             enddo
          endif
          q_M1_old = q_M1; M1_matter_source = 0.0d0
          call M1_reconstruct
          call M1_closure
          call M1_rotation_shift
          call M1_explicitterms(dtc,1.0d0)
          B_M1 = -flux_M1; C_M1 = -flux_M1_energy; D_M1 = flux_M1_scatter
          call M1_implicitstep(dtc,1.0d0)
          call M1_angmom(dtc)
          do j=1,ng                                 ! flux seen by the static observer: gam (F + 2/3 vphi Prphi)
             Fp = q_M1(ko,1,j,2)/X(ko)
             if (M1_carry_j) then
                s1 = M1_phi_transport(q_M1(ko,1,j,1),Fp,q_M1(ko,1,j,3)*q_M1(ko,1,j,1)/X(ko)**2,q_M1_extra(ko,1,j,4),W_M1(ko),v_M1(ko))
                Fp = Fp+twothirds*vphi(ko)*s1*hphi_M1(ko,1)*q_M1(ko,1,j,1)
             endif
             Fp = gam_M1(ko)*Fp*(4.0d0*pi*x1(ko)*alp(ko))**2
             L1 = L1+Fp*dtc
             ! number: the groups hold energies seen by the gas. Current of a group: W (F - v P)/energy
             LN = LN+(4.0d0*pi*x1(ko))**2*alp(ko)*dtc*nulibtable_inv_energies(j)*W_M1(ko)* &
                  (q_M1(ko,1,j,2)/X(ko)-v_M1(ko)*q_M1(ko,1,j,3)*q_M1(ko,1,j,1)/X(ko)**2)
          enddo
       enddo
       L1 = L1/tav; LN = LN/tav; LJ = (J_escaped_M1-LJ)/tav
       if (abs(L1/L0-1.0d0).lt.1.0d-6.and.t.gt.1000.0d0.or.t.gt.ex) exit
       L0 = L1
    enddo
    write(*,'(a,i1,a,i2,a,i5,a,i3,a,1p,e14.7,a,e14.7,a,e14.7,a,0p,f11.7,a,f9.1,a,1p,e9.1,a)') '{"level":',level,',"species":',isp,',"zones":',nz,',"groups":',ng, &
         ',"number":',LN,',"energy":',L1,',"J":',LJ,',"mean":',L1/LN/alp(ghosts1+nz),',"time":',t,',"change":',L1/L0-1.0d0,'}'
    if (command_argument_count().ge.6) then
       call get_command_argument(6,a)
       open(10,file=a)
       do k=ghosts1+1,ghosts1+nz
          write(10,'(1p,400e14.6)') x1(k),L_M1(k,1),q_M1(k,1,:,1),q_M1(k,1,:,2)/X(k)
       enddo
       close(10)
    endif
  end subroutine star_run

  real*8 function edge(s)
    implicit none
    real*8, intent(in) :: s
    edge = 2.0d0*s
    if (s.gt.3.0d0) edge = 6.0d0+2.0d0*1.23d0*(1.23d0**(s-3.0d0)-1.0d0)/0.23d0
  end function edge
  subroutine initialize_vars_wrap()
    do_rotation = .true.; do_M1 = .true.; GR = .true.; do_turbulence = .false.
    call allocate_vars
    call initialize_vars                             ! resets the sizes
    ghosts1 = 4; n1 = nz+2*ghosts1; number_species = 1; number_groups = ng; number_eas = 3; M1_imaxradii = nz+ghosts1
    call initialize_arrays
    do_rotation = .true.
  end subroutine initialize_vars_wrap
end program test_sphere

real*8 function M1_testcase_travelling_pulse(r,t,i)
  implicit none
  real*8 :: r,t
  integer :: i
  M1_testcase_travelling_pulse = 0.0d0
end function M1_testcase_travelling_pulse
real*8 function M1_testcase_diffusion_wave(r,t,kap,i,n)
  implicit none
  real*8 :: r,t,kap
  integer :: i,n
  M1_testcase_diffusion_wave = 0.0d0
end function M1_testcase_diffusion_wave
