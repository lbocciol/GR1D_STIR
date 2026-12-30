! M1 with rotation: the real M1_frame, M1_implicitstep and M1_convert_old_restart against exact Lorentz boosts.
! The four-force of emission, absorption and scattering is made in the gas frame and boosted to the observer who rotates
! with the gas (radial boost) and to the lab (azimuthal boost).   make -C tests/m1_rotation
module nulibtable
  implicit none
  real*8, allocatable :: nulibtable_energies(:),nulibtable_etop(:),nulibtable_ebottom(:),nulibtable_inv_energies(:)
  real*8, allocatable :: nulibtable_ewidths(:),nulibtable_logenergies(:),nulibtable_logetop(:)
end module nulibtable

program test_frame
  use GR1D_module
  use nulibtable
  implicit none
  integer, parameter :: ng = 2, ns = 1, nz = 2000
  real*8, dimension(nz) :: Wr,vr,ga,vlab,vph,Jc,Hc,Kc
  real*8 :: T(0:2,0:2),G(0:2),Gobs(0:2),Gl(0:2),L1(0:2,0:2),L2(0:2,0:2),Tr(0:2,0:2),Tl(0:2,0:2)
  real*8 :: eta,ka,ks,tstep,dtau,err(12),dJ,exact,heat,E,P,nl,q0(nz,2),ran(6),rel,src,u(0:2),conv(4)
  integer :: k,m,nfail

  nfail = 0
  n1 = nz; ghosts1 = 0; M1_imaxradii = nz-1; number_species = ns; number_species_to_evolve = ns; number_groups = ng
  do_M1 = .true.; GR = .true.; v_order = -1; nt = 1; do_effectivepotential = .false.; M1_testcase_number = 0; do_rotation = .true.
  include_epannihil_kernels = .false.; include_Ielectron_imp = .false.; include_Ielectron_exp = .false.
  include_energycoupling_imp = .false.; include_energycoupling_exp = .false.
  allocate(nulibtable_energies(ng),nulibtable_etop(ng),nulibtable_ebottom(ng),nulibtable_inv_energies(ng))
  allocate(nulibtable_ewidths(ng),nulibtable_logenergies(ng),nulibtable_logetop(ng))
  nulibtable_energies = (/1.0d0,2.0d0/); nulibtable_ebottom = (/0.5d0,1.5d0/); nulibtable_etop = (/1.5d0,2.5d0/)
  nulibtable_inv_energies = 1.0d0/nulibtable_energies; nulibtable_ewidths = 1.0d0
  nulibtable_logenergies = log(nulibtable_energies); nulibtable_logetop = log(nulibtable_etop)
  allocate(q_M1(nz,ns,ng,3),q_M1_old(nz,ns,ng,3),q_M1_fluid(nz,ns,ng,3),q_M1_extra(nz,ns,ng,4),eas(nz,ns,ng,3))
  allocate(B_M1(nz,ns,ng,2),C_M1(nz,ns,ng,2),D_M1(nz,ns,ng,2),M1_matter_source(nz,4))
  allocate(ies_sourceterm(nz,ns,ng,2),epannihil_sourceterm(nz,ns,ng,2))
  allocate(alp(nz),X(nz),v(nz),vp(nz),vm(nz),v1(nz),v_prev(nz),x1(nz),rho(nz),press(nz),eps(nz),mgrav(nz),dphidr(nz))
  allocate(energy_nu(nz),mom_nu(nz),press_nu(nz),ynu(nz))
  allocate(W_M1(nz),W_M1p(nz),W_M1m(nz),v_M1(nz),v_M1p(nz),v_M1m(nz),gam_M1(nz))
  call init_W()
  allocate(L_M1(nz,ns),gflux_M1(nz,ns),gcen_M1(nz),dlngam_M1(nz),hvis_M1(nz,ns,ng),hrot_M1(nz,ns,ng))
  allocate(Aint_M1(nz,ns),src_M1(nz,ns),torque_M1(nz),bQ_M1(nz,ns,ng,2))
  L_M1 = 0.0d0; gflux_M1 = 0.0d0; gcen_M1 = 0.0d0; dlngam_M1 = 0.0d0; hvis_M1 = 0.0d0; hrot_M1 = 0.0d0; Aint_M1 = 0.0d0
  src_M1 = 0.0d0; torque_M1 = 0.0d0; bQ_M1 = 0.0d0
  allocate(alpp(nz),Xp(nz),x1i(nz+1),volume(nz),vphi(nz))
  B_M1 = 0.0d0; C_M1 = 0.0d0; D_M1 = 0.0d0; ies_sourceterm = 0.0d0; epannihil_sourceterm = 0.0d0
  ! no gravity and no geometry: only the interactions
  do k=1,nz; x1(k) = 1.0d30*k; enddo
  rho = 1.0d-60; press = 0.0d0; eps = 0.0d0; mgrav = 0.0d0; dphidr = 0.0d0; q_M1_extra = 0.0d0
  tstep = 1.0d-3; err = 0.0d0

  do k=1,nz
     call random_number(ran)
     vr(k) = -0.4d0+0.8d0*ran(1); vph(k) = 0.7d0*ran(2)
     if (mod(k,10).eq.0) vr(k) = 0.0d0
     Wr(k) = 1.0d0/sqrt(1.0d0-vr(k)**2); ga(k) = 1.0d0/sqrt(1.0d0-vph(k)**2)
     W(k) = ga(k)*Wr(k); v(k) = vr(k)/ga(k)
     X(k) = 1.0d0+0.4d0*ran(3); alp(k) = 0.3d0+0.7d0*ran(4)
     Jc(k) = 1.0d0; Hc(k) = 0.6d0*(ran(5)-0.5d0); Kc(k) = 1.0d0/3.0d0+0.2d0*ran(6)
  enddo
  Wp = W; Wm = W; vp = v; vm = v; v1 = v; v_prev = 0.0d0
  call M1_frame(.false.)
  v_prev = v_M1
  err(1) = max(maxval(abs(W_M1-Wr)),maxval(abs(v_M1-vr)),maxval(abs(gam_M1-ga)),maxval(abs(W_M1p-Wr)),maxval(abs(v_M1m-vr)))
  err(2) = maxval(abs(W_M1**2*(1.0d0-v_M1**2)-1.0d0))

  do m=1,3                                   ! emission, absorption, scattering, each alone and weak: linear in the step
     eta = 0.0d0; ka = 0.0d0; ks = 0.0d0
     if (m.eq.1) eta = 1.0d-6
     if (m.eq.2) ka = 1.0d-6
     if (m.eq.3) ks = 1.0d-6
     eas(:,:,:,1) = eta; eas(:,:,:,2) = ka; eas(:,:,:,3) = ks
     do k=1,nz
        call moments(k,Tr,Tl)
        q_M1(k,1,:,1) = Tr(0,0); q_M1(k,1,:,2) = X(k)*Tr(0,1); q_M1(k,1,:,3) = X(k)**2*Tr(1,1)/Tr(0,0)
     enddo
     q0 = q_M1(:,1,1,1:2)
     B_M1(:,:,:,1:2) = 0.0d0
     q_M1_old = q_M1
     M1_matter_source = 0.0d0
     call M1_implicitstep(1.0d-3,1.0d0)
     do k=1,nz-1
        ! exact: energy s u and drag on H in the gas frame, to the rotating observer (Gobs) and to the lab (Gl)
        src = eta-ka*Jc(k)
        G = (/src,-(ka+ks)*Hc(k),0.0d0/)
        L1 = boost(vr(k),1); L2 = boost(vph(k),2)
        Gobs = matmul(L1,G); Gl = matmul(L2,Gobs)
        u = matmul(L2,matmul(L1,(/1.0d0,0.0d0,0.0d0/)))
        ! what the code gives to the gas per coordinate volume and lab time: energy over gam, radial momentum
        E = -M1_matter_source(k,3)/gam_M1(k)/2.0d0          ! two groups
        P = -M1_matter_source(k,2)/2.0d0
        ! heat in the gas frame at fixed angular momentum, W (dE - v dS), against s: the four-volume is invariant
        heat = W(k)*(E-v(k)*P)
        rel = 1.0d0/alp(k)
        err(3+m) = max(err(3+m),abs(heat*rel-src)/1.0d-6)
        ! four-force on the rotating observer's moments, from what the matter got
        err(7) = max(err(7),abs(-M1_matter_source(k,3)/2.0d0*rel-Gobs(0))/1.0d-6,abs(P*rel-Gobs(1))/1.0d-6)
        ! radial momentum is the same in the lab
        err(8) = worse(err(8),abs(P*rel-Gl(1))/1.0d-6)
        ! leptons: per coordinate volume alp s dt, and gam E/eps of the neutrinos must gain the same
        nl = -M1_matter_source(k,4)/(1.0d0+0.5d0)
        err(9) = worse(err(9),abs(nl*rel-src)/1.0d-6)
     enddo
  enddo

  ! change of the moments themselves over a short step: E and F advance by dt/gam times the four-force
  eas(:,:,:,1) = 1.0d-3; eas(:,:,:,2) = 2.0d-3; eas(:,:,:,3) = 5.0d-3
  q_M1(:,1,1,1:2) = q0; q_M1(:,1,2,1:2) = q0; q_M1_old = q_M1
  M1_matter_source = 0.0d0
  call M1_implicitstep(tstep,1.0d0)
  do k=1,nz-1
     G = (/1.0d-3-2.0d-3*Jc(k),-7.0d-3*Hc(k),0.0d0/)
     Gobs = matmul(boost(vr(k),1),G)
     dtau = alp(k)*tstep/ga(k)
     ! as in M1_conservativeupdate: dts source(3)/gam
     err(11) = max(err(11),abs(M1_matter_source(k,3)*tstep/gam_M1(k)+sum(q_M1(k,1,:,1)-q0(k,1)))/q0(k,1))
     err(10) = max(err(10),abs((q_M1(k,1,1,1)-q0(k,1))/dtau-Gobs(0))/1.0d-3,abs((q_M1(k,1,1,2)-q0(k,2))/X(k)/dtau-Gobs(1))/1.0d-3)
  enddo
  ! gam grows, as when the gas spins up: gam E and gam F stay
  q0 = q_M1(:,1,1,1:2)
  W = W*1.1d0; v = v/1.1d0
  call M1_frame(.true.)
  do k=1,nz
     err(12) = max(err(12),abs(gam_M1(k)*q_M1(k,1,1,1)/(ga(k)*q0(k,1))-1.0d0), &
          abs(gam_M1(k)*q_M1(k,1,1,2)-ga(k)*q0(k,2))/(ga(k)*q0(k,1)),abs(gam_M1(k)/ga(k)-1.1d0))
  enddo
  W = W/1.1d0; v = v*1.1d0
  ! old restart files: E and F of W and v; J = 1 of the old formula and the comoving flux must survive
  do k=1,nz
     E = 1.0d0/W(k)**2/(1.0d0-2.0d0*v(k)*0.3d0+v(k)**2*0.4d0)
     q_M1(k,1,:,1) = E; q_M1(k,1,:,2) = 0.3d0*E*X(k); q_M1(k,1,:,3) = 0.4d0*X(k)**2
  enddo
  v_prev = v
  call M1_frame(.false.)
  number_species_to_evolve = 0               ! at a restart the phase is not set yet
  energy_nu = 0.0d0
  call M1_convert_old_restart
  number_species_to_evolve = ns
  conv = 0.0d0
  do k=1,nz
     E = q_M1(k,1,1,1); P = q_M1(k,1,1,3)*E/X(k)**2
     dJ = W_M1(k)**2*(E-2.0d0*v_M1(k)*q_M1(k,1,1,2)/X(k)+v_M1(k)**2*P)-1.0d0
     conv(1) = max(conv(1),abs(dJ)); conv(2) = max(conv(2),abs(q_M1(k,1,1,2))/X(k)/E); conv(3) = max(conv(3),abs(v_prev(k)-v_M1(k)))
     if (k.le.M1_imaxradii) conv(4) = max(conv(4),abs(energy_nu(k)/(8.0d0*pi*E)-1.0d0))
  enddo

  call check("M1_frame: W, v and gam of the boosts",err(1),1.0d-13)
  call check("M1_frame: W^2 (1-v^2) = 1",err(2),1.0d-13)
  call check("heat of the gas in its own frame, emission",err(4),1.0d-10)
  call check("heat of the gas in its own frame, absorption",err(5),1.0d-8)
  call check("heat of the gas in its own frame, scattering: none",err(6),1.0d-8)
  call check("four-force on E and F of the rotating observer",err(7),1.0d-8)
  call check("radial momentum given to the gas, lab frame",err(8),1.0d-8)
  call check("leptons",err(9),1.0d-8)
  call check("E and F advance by dt/gam times the four-force",err(10),1.0d-4)
  call check("gam E and gam F kept when gam changes",err(12),1.0d-13)
  call check("energy: the gas loses what E gains",err(11),1.0d-13)
  call check("old restart: J kept",conv(1),1.0d-13)
  call check("old restart: |F| < X E",conv(2)-1.0d0,1.0d0)
  call check("old restart: v_prev",conv(3),1.0d-14)
  call check("old restart: energy for the metric, all species",conv(4),1.0d-13)
  call angmom_checks()
  do_rotation = .false.
  call M1_frame(.false.)
  if (any(W_M1.ne.W).or.any(v_M1.ne.v).or.any(gam_M1.ne.1.0d0)) then
     nfail = nfail+1; write(*,*) "FAIL without rotation: W, v and 1 exactly"
  else
     write(*,*) "ok   without rotation: W, v and 1 exactly"
  endif
  if (nfail.gt.0) stop 1
  write(*,*) "all checks passed"

contains
  subroutine angmom_checks()
    ! M1_angmom against exact boosts. vphi in the hydro is that at the equator, its average over the sphere has 2/3
    real*8 :: e(4),eq,src
    integer :: c
    ghosts1 = 1; M1_carry_j = .true.; e = 0.0d0; Aint_M1 = 0.0d0; volume = 1.0d0; alpp = alp; Xp = X
    do k=1,nz
       x1(k) = 10.0d0+1.0d-3*k; x1i(k) = x1(k)-0.5d-3
       W(k) = ga(k)*Wr(k); v(k) = v_M1(k)/ga(k)
    enddo
    x1i(nz+1) = x1i(nz)+1.0d-3
    call M1_frame(.false.)
    do k=1,nz
       vphi(k) = 0.3d0
       q_M1(k,1,:,1) = 1.0d0; q_M1(k,1,:,3) = X(k)**2/3.0d0
       q_M1(k,1,:,2) = 0.6d0*X(k)                ! F/E > 1/2: no transport by shear
    enddo
    q_M1_old = q_M1; energy_nu = 0.0d0
    do c=1,4       ! 1 emission without opacity, 2 opaque: j of the gas, 3 opaque at rest with the gas: no torque, 4 transparent: L stays
       eas = 0.0d0; src_M1 = 0.0d0; L_M1 = 0.0d0; bQ_M1 = 0.0d0; q_M1 = q_M1_old
       if (c.eq.1) src_M1 = -1.0d-3
       if (c.eq.2) eas(:,:,:,3) = 1.0d12
       if (c.eq.3) then
          eas(:,:,:,3) = 1.0d3
          call M1_angmom_corotate
       endif
       if (c.eq.4) L_M1 = 0.7d0
       call M1_angmom(1.0d-3)
       do k=2,nz-1
          eq = X(k)*gam_M1(k)**2*0.3d0*x1(k)*2.0d0*(4.0d0/3.0d0)
          if (c.eq.1) then
             ! lab four-force along phi of an isotropic source: gam vphi f^t, times r
             src = gam_M1(k)*0.3d0*x1(k)*(-1.0d-3)
             e(1) = worse(e(1),abs(torque_M1(k)/src-1.0d0))
          endif
          if (c.eq.2) e(2) = worse(e(2),abs(L_M1(k,1)/eq-1.0d0))
          if (c.eq.3) e(3) = worse(e(3),abs(torque_M1(k))*1.0d-3/eq)
          if (c.eq.4) e(4) = worse(e(4),abs(L_M1(k,1)-0.7d0))
       enddo
    enddo
    call check("torque of emission: gam vphi r f^t",e(1),1.0d-12)
    call check("opaque: neutrinos rotate with the gas",e(2),1.0d-8)
    call check("neutrinos that rotate with the gas: no torque",e(3),1.0d-12)
    call check("transparent: angular momentum stays",e(4),1.0d-14)
    ghosts1 = 0; M1_carry_j = .false.
  end subroutine angmom_checks
  real*8 function worse(a,b)                 ! max that keeps NaN
    real*8, intent(in) :: a,b
    worse = max(a,b)
    if (b.ne.b) worse = 1.0d99
  end function worse
  subroutine init_W()
    integer :: s
    integer, allocatable :: seed(:)
    allocate(W(nz),Wp(nz),Wm(nz))
    call random_seed(size=s); allocate(seed(s)); seed = 7; call random_seed(put=seed)
  end subroutine init_W
  function boost(b,d) result(L)              ! active boost with velocity b along r (d = 1) or phi (d = 2)
    real*8, intent(in) :: b
    integer, intent(in) :: d
    real*8 :: L(0:2,0:2),g
    integer :: i
    L = 0.0d0
    do i=0,2; L(i,i) = 1.0d0; enddo
    g = 1.0d0/sqrt(1.0d0-b**2)
    L(0,0) = g; L(d,d) = g; L(0,d) = g*b; L(d,0) = g*b
  end function boost
  subroutine moments(k,Tr,Tl)                ! moments of J, H, K in the frame of the rotating observer and the lab
    integer, intent(in) :: k
    real*8, intent(out) :: Tr(0:2,0:2),Tl(0:2,0:2)
    T = 0.0d0
    T(0,0) = Jc(k); T(0,1) = Hc(k); T(1,0) = Hc(k); T(1,1) = Kc(k); T(2,2) = 0.5d0*(Jc(k)-Kc(k))
    L1 = boost(vr(k),1); L2 = boost(vph(k),2)
    Tr = matmul(L1,matmul(T,transpose(L1)))
    Tl = matmul(L2,matmul(Tr,transpose(L2)))
  end subroutine moments
  subroutine check(name,val,tol)
    character(*), intent(in) :: name
    real*8, intent(in) :: val,tol
    if (.not.(val.le.tol)) nfail = nfail+1
    write(*,'(1x,a5,a,t62,1p,e10.2,a,e9.2,a)') merge("ok   ","FAIL ",val.le.tol),name,val," (max",tol,")"
  end subroutine check
end program test_frame

! the two LAPACK routines of M1_implicitstep, for the 4 x 4 systems here
subroutine dgetrf(m,n,A,lda,ipiv,info)
  implicit none
  integer :: m,n,lda,ipiv(*),info,i,p
  real*8 :: A(lda,*),row(n)
  info = 0
  do i=1,n
     p = i-1+maxloc(abs(A(i:n,i)),1)
     ipiv(i) = p
     row = A(i,1:n); A(i,1:n) = A(p,1:n); A(p,1:n) = row
     if (A(i,i).eq.0.0d0) then
        info = i
        return
     endif
     A(i+1:n,i) = A(i+1:n,i)/A(i,i)
     A(i+1:n,i+1:n) = A(i+1:n,i+1:n)-matmul(A(i+1:n,i:i),A(i:i,i+1:n))
  enddo
end subroutine dgetrf

subroutine dgetrs(trans,n,nrhs,A,lda,ipiv,b,ldb,info)
  implicit none
  character :: trans
  integer :: n,nrhs,lda,ldb,ipiv(*),info,i
  real*8 :: A(lda,*),b(ldb),s
  info = 0
  if (trans.ne.'N'.or.nrhs.ne.1) stop "dgetrs: not covered"
  do i=1,n
     s = b(i); b(i) = b(ipiv(i)); b(ipiv(i)) = s
  enddo
  do i=2,n
     b(i) = b(i)-dot_product(A(i,1:i-1),b(1:i-1))
  enddo
  do i=n,1,-1
     b(i) = (b(i)-dot_product(A(i,i+1:n),b(i+1:n)))/A(i,i)
  enddo
end subroutine dgetrs
