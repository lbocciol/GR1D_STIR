! P1-P5, P7-P11: the implicit solver
program test_implicit
  use test_utils
  implicit none
  integer, parameter :: ng = ng12
  real*8, dimension(ng) :: w,ecen,f0,f,fp
  real*8, dimension(ng-1) :: h,eint,theta,Gam,wn,bedge,ghat,ez,Fc,Fk
  real*8 :: T,rho,dt,s,sold,x,eta,lo,hi,num,worst(12),stiff,Q(0:8),Qref,Tn,SA
  integer :: i,j,it,ierr,n,nerr,itmax,ncase,nsub,nsplit,itsum,nredo
  logical :: ok
  character(60) :: tag
  real*8 :: hf(ng),chi(ng),werr(10)
  real*8, parameter :: Treal = 8.6206415623d+00
  real*8, parameter :: freal(ng) = (/9.9522467332d-01,9.9871235618d-01,9.9972759769d-01,1.0000226282d+00, &
       1.0000704504d+00,1.0000428258d+00,1.0000041648d+00,9.9967377740d-01, &
       9.9403175857d-01,5.6199022832d-01,8.7607898793d-04,1.6029677800d-08/)
  real*8, parameter :: hreal(ng) = (/2.0085196853d-04,3.6213986453d-04,2.8545461777d-04,1.7446078974d-04, &
       1.0778871488d-04,7.3945041485d-05,5.9519913478d-05,4.1352101105d-05, &
       2.0545093611d-05,1.4933247522d-03,1.9993870443d-04,1.6866673721d-04/)
  real*8, parameter :: chireal(ng) = (/3.3333334947d-01,3.3333338579d-01,3.3333336592d-01,3.3333334551d-01, &
       3.3333333798d-01,3.3333333552d-01,3.3333333475d-01,3.3333333402d-01, &
       3.3333333350d-01,3.3333422490d-01,3.3333334932d-01,3.3333334471d-01/)

  call grid12(w,h,eint,theta,ecen)
  call seed_rng()

  ! P2, P3, P4: random states
  worst = 0.0d0; nerr = 0; itmax = 0; nsplit = 0; itsum = 0; nredo = 0
  do i=1,20000
     call random_zone(eint,T,rho,Gam,wn,SA)
     call random_spectrum(ecen,f0)
     dt = rndlog(1.0d-8,5.0d-6)*clight
     bedge = 1.0d0
     if (mod(i,2).eq.0) call physical_blocking(ecen,eint,f0,Gam,wn,SA,dt,bedge)
     call kom_implicit(ng,w,h,theta,f0,T,Gam,bedge,dt,f,it,ierr)
     itsum = itsum+it
     if (ierr.gt.0) nredo = nredo+1
     if (ierr.lt.0) then
        nerr = nerr+1
        if (mod(i,2).eq.1) worst(5) = worst(5)+1.0d0
        cycle
     endif
     itmax = max(itmax,it)
     worst(1) = max(worst(1),abs(sum(w*f)-sum(w*f0))/sum(w*f0))
     s = 0.0d0; x = 0.0d0
     do j=1,ng-1
        s = s+w(j)*(f(j)-f0(j))
        Fc(j) = s
        x = x+s*h(j)
     enddo
     worst(2) = max(worst(2),abs(sum(w*ecen*(f-f0))+x)/sum(w*ecen*f0))
     if (.not.(minval(f).gt.0.0d0.and.maxval(f).le.kom_fcap)) &
          worst(3) = worst(3)+1.0d0
     ! an unsplit step solves the backward Euler equations
     call kom_step(ng,w,h,theta,f0,T,Gam,bedge,dt,1.0d0+1.0d-12,f,it,ok)
     if (.not.ok) nsplit = nsplit+1
     call kom_edge_rates(ng,h,theta,f0,T,Gam,ghat,ez)
     call kom_flux(ng,f,ghat,ez,bedge,Fk)
     if (ok) then
        do j=1,ng-1
           x = dt*ghat(j)*max(f(j+1),ez(j)*f(j))+sum(w*f0)
           worst(4) = max(worst(4),abs(dt*Fk(j)-Fc(j))/x)
        enddo
     endif
  enddo
  call check("P2 number conserved",worst(1),1.0d-14)
  call check("P3 dE = -sum F h",worst(2),1.0d-12)
  call check("P4 states with f outside of (0,1]",worst(3),0.0d0)
  call check("P4 isotropic states without a solution",worst(5),0.0d0)
  call check("P4 anisotropic states without a solution",dble(nerr),0.0d0)
  call check("P4 mean number of Newton iterations",dble(itsum)/2.0d4,6.0d0)
  write(*,*) "redone with b = 1:",nredo,"of 20000"
  call check("P4 Newton iterations",dble(itmax),15.0d0)
  call check("backward Euler equations fulfilled",worst(4),1.0d-10)
  write(*,*) "states that needed sub-steps:",nsplit,"of 20000"
  call check("P4 fraction that needed sub-steps",nsplit/2.0d4,1.0d-3)

  ! P1: stationary spectrum
  worst = 0.0d0
  do i=1,2000
     call random_zone(eint,T,rho,Gam,wn,SA)
     bedge = 1.0d0
     eta = rnd(-50.0d0,50.0d0)
     do j=1,ng
        f0(j) = fermi(ecen(j)/T-eta)
     enddo
     call kom_implicit(ng,w,h,theta,f0,T,Gam,bedge,5.0d-6*clight,f,it,ierr)
     worst(1) = max(worst(1),abs(sum(w*ecen*(f-f0)))/sum(w*ecen*f0))
     if (ierr.lt.0) worst(2) = worst(2)+1.0d0
  enddo
  call check("P1 one stiff step keeps the energy of FD at T",worst(1),1.0d-11)
  call check("P1 no solver error",worst(2),0.0d0)

  ! P5: relaxation
  worst = 0.0d0
  do i=1,30
     call random_zone(eint,T,rho,Gam,wn,SA)
     T = rndlog(3.0d0,60.0d0)   ! colder: the lowest edges need too many steps at a stiffness of 1d5
     call kom_gamma(ng,eint,T,rho/kom_amu_cgs*0.7d0,rho/kom_amu_cgs*0.3d0,1.0d0,kom_sigma0,2,Gam,bedge)
     bedge = 1.0d0
     call random_spectrum(ecen,f0)
     num = sum(w*f0)
     f = f0
     sold = freeE(f0)
     stiff = 1.0d-3
     do n=1,20000
        fp = f
        call kom_edge_rates(ng,h,theta,fp,T,Gam,ghat,ez)
        dt = stiff/maxval(ghat/min(w(1:ng-1),w(2:ng)))
        stiff = min(1.3d0*stiff,1.0d5)     ! GR1D reaches about 1d5
        call kom_implicit(ng,w,h,theta,fp,T,Gam,bedge,dt,f,it,ierr)
        if (ierr.lt.0) worst(3) = worst(3)+1.0d0
        s = freeE(f)
        worst(1) = max(worst(1),(s-sold)/sum(w*fp*(1.0d0+ecen/T)+w*abs(entr(fp))))
        sold = s
     enddo
     lo = -400.0d0; hi = 400.0d0
     do n=1,200
        eta = 0.5d0*(lo+hi)
        s = 0.0d0
        do j=1,ng
           s = s+w(j)*fermi(ecen(j)/T-eta)
        enddo
        if (s.gt.num) then
           hi = eta
        else
           lo = eta
        endif
     enddo
     do j=1,ng
        s = fermi(ecen(j)/T-eta)
        if (s.gt.1.0d-60) worst(2) = max(worst(2),abs(f(j)/s-1.0d0))
     enddo
  enddo
  call check("P5 free energy never rises (rounding: 1d5 x machine eps)",worst(1),1.0d-12)
  call check("P5 relaxes to FD(T, same number)",worst(2),1.0d-9)
  call check("P5 no solver error",worst(3),0.0d0)

  ! P7, P8: stiffness dt Ghat/w (largest over the edges)
  do n=-3,9
     if (n.gt.5.and.n.lt.9) cycle
     worst = 0.0d0; nerr = 0
     do i=1,2000
        call random_zone(eint,T,rho,Gam,wn,SA)
        call random_spectrum(ecen,f0)
        call kom_edge_rates(ng,h,theta,f0,T,Gam,ghat,ez)
        stiff = maxval(ghat/min(w(1:ng-1),w(2:ng)))
        dt = 10.0d0**n/stiff
        bedge = 1.0d0
        if (mod(i,2).eq.0) call physical_blocking(ecen,eint,f0,Gam,wn,SA,dt,bedge)
        call kom_implicit(ng,w,h,theta,f0,T,Gam,bedge,dt,f,it,ierr)
        if (ierr.lt.0) then
           nerr = nerr+1
           if (mod(i,2).eq.1) worst(3) = worst(3)+1.0d0
           if (any(f.ne.f0)) worst(1) = 1.0d0
        else
           if (.not.(minval(f).ge.0.0d0.and.maxval(f).le. &
                kom_fcap)) worst(1) = 1.0d0
           worst(2) = max(worst(2),abs(sum(w*f)/sum(w*f0)-1.0d0))
        endif
     enddo
     write(tag,'(a,i3)') "P7/P8 stiffness 1e",n
     if (n.le.5) call check(trim(tag)//": failures, isotropic",worst(3),0.0d0)
     if (n.le.5) call check(trim(tag)//": fraction of failures, all",nerr/2.0d3,1.0d-3)
     if (n.gt.5) write(*,*) trim(tag),": unsolved",nerr,"of 2000"
     call check(trim(tag)//": valid, or unchanged with an error code",worst(1),0.0d0)
     call check(trim(tag)//": number",worst(2),1.0d-14)
  enddo

  ! any b in [0,1], also those no distribution of fermions has: with b < 1 the stationary f is FD/b, up to 1/b
  worst = 0.0d0; nerr = 0
  do i=1,20000
     call random_zone(eint,T,rho,Gam,wn,SA)
     call random_spectrum(ecen,f0)
     do j=1,ng-1
        bedge(j) = rnd(0.0d0,1.0d0)
     enddo
     call kom_implicit(ng,w,h,theta,f0,T,Gam,bedge,rndlog(1.0d-8,5.0d-6)*clight,f,it,ierr)
     if (ierr.lt.0) then
        nerr = nerr+1
        if (any(f.ne.f0)) worst(1) = worst(1)+1.0d0
     else
        if (.not.(minval(f).gt.0.0d0.and.maxval(f).le.kom_fcap)) worst(1) = worst(1)+1.0d0
        worst(2) = max(worst(2),abs(sum(w*f)/sum(w*f0)-1.0d0))
     endif
  enddo
  write(*,*) "random b: unsolved",nerr,"of 20000"
  call check("random b: states without a solution",dble(nerr),0.0d0)
  call check("random b: valid",worst(1),0.0d0)
  call check("random b: number",worst(2),1.0d-14)

  ! P9: extreme spectra
  worst = 0.0d0; werr = 0.0d0
  do i=1,500
     call random_zone(eint,T,rho,Gam,wn,SA)
     dt = rndlog(1.0d-8,5.0d-6)*clight
     do ncase=1,10
        f0 = 0.3d0
        bedge = 1.0d0
        select case (ncase)
        case (1); f0(8:) = 1.0d-90
        case (2); f0(:5) = 1.0d-90
        case (3); f0 = 1.0d-90; f0(1+mod(i,ng)) = 1.0d0
        case (4); f0(1:ng:2) = 1.0d-90
        case (5); f0(1+mod(i,ng)) = 1.01d0
        case (6); f0 = 1.0d0; f0(3) = 1.01d0; f0(9:) = 1.0d-90
        case (7); f0 = 0.0d0; f0(1+mod(i,ng)) = 1.0d-100
        case (8); f0 = 1.0d0; f0(2:5) = 1.0d0+6.0d-4; f0(10:) = 1.0d-3
        case (9); f0 = 1.0d0; f0(2:7) = 1.05d0; f0(10:) = 1.0d-3
        case (10)                 ! nearly full, far from equilibrium, b < 1
           do j=1,ng
              f0(j) = 1.0d0-10.0d0**rnd(-6.0d0,-1.0d0)
              bedge(min(j,ng-1)) = rnd(0.0d0,1.0d0)
           enddo
        end select
        if (ncase.eq.8.or.ncase.eq.9) bedge = rnd(0.9d0,1.0d0)
        call kom_implicit(ng,w,h,theta,f0,T,Gam,bedge,dt,f,it,ierr)
        worst(1) = max(worst(1),abs(sum(w*f)-sum(w*f0))/sum(w*f0))
        if (ierr.lt.0) werr(ncase) = werr(ncase)+1.0d0
        if (.not.(minval(f).ge.0.0d0)) worst(2) = worst(2)+1.0d0
        if (ncase.ne.7.and..not.(minval(f).gt.0.0d0)) worst(2) = worst(2)+1.0d0
        if (maxval(f).gt.max(1.0d0,maxval(f0))*kom_fcap) worst(3) = worst(3)+1.0d0
     enddo
  enddo
  call check("P9 number",worst(1),1.0d-13)
  call check("P9 f > 0",worst(2),0.0d0)
  call check("P9 f not above max(1, max f0)",worst(3),0.0d0)
  do ncase=1,10
     write(tag,'(a,i3,a)') "P9 case",ncase,": without a solution"
     call check(trim(tag),werr(ncase),0.0d0)
  enddo

  ! regression: electron neutrinos in zone 31 of a 20 Msun run 0.2 ms before bounce, f - 1 = 7d-5 in some
  ! groups and |H|/J = 1d-4. Must be solved without a rise of max f, and the excess must go away with time
  f0 = freal; T = Treal; hf = hreal; chi = chireal
  x = 1.281d14/kom_amu_cgs
  call kom_gamma(ng,eint,T,0.72d0*x,0.26d0*x,1.0d0,kom_sigma0,2,Gam,wn)
  call kom_blocking(ng,f0,hf,chi,1.0d0,wn,bedge)
  worst = 0.0d0
  do n=1,20000
     fp = f0
     if (n.gt.1) fp = f
     call kom_implicit(ng,w,h,theta,fp,T,Gam,bedge,1.576d-7*clight,f,it,ierr)
     if (ierr.lt.0) worst(1) = worst(1)+1.0d0
     worst(2) = max(worst(2),maxval(f)-maxval(fp))
  enddo
  call check("f > 1 from GR1D: steps without a solution",worst(1),0.0d0)
  call check("f > 1 from GR1D: largest rise of max f in a step",worst(2),1.0d-8)
  call check_true("f > 1 from GR1D: removed after many steps",maxval(f).le.1.0d0)

  ! the same with a larger excess, f = 1.0106 (18 groups reach 1.0104)
  f0 = freal
  where (f0.gt.1.0d0) f0 = 1.0d0+150.0d0*(f0-1.0d0)
  worst = 0.0d0
  do n=1,20000
     fp = f0
     if (n.gt.1) fp = f
     call kom_implicit(ng,w,h,theta,fp,T,Gam,bedge,1.576d-7*clight,f,it,ierr)
     if (ierr.lt.0) worst(1) = worst(1)+1.0d0
  enddo
  call check("f = 1.0106 from GR1D: steps without a solution",worst(1),0.0d0)
  call check_true("f = 1.0106 from GR1D: excess gets smaller",maxval(f).lt.maxval(f0))

  ! P10: order in time of the heating over 5d-7 s
  T = 3.0d0
  do j=1,ng
     f0(j) = fermi(ecen(j)/5.5d0)
  enddo
  x = 1.0d13/kom_amu_cgs
  call kom_gamma(ng,eint,T,0.8d0*x,0.2d0*x,1.0d0,kom_sigma0,2,Gam,bedge)
  bedge = 1.0d0
  do i=0,9
     nsub = 2**i
     if (i.eq.9) nsub = 2**15
     f = f0
     do n=1,nsub
        fp = f
        call kom_implicit(ng,w,h,theta,fp,T,Gam,bedge,5.0d-7*clight/nsub,f,it,ierr)
     enddo
     s = -sum(w*ecen*(f-f0))
     if (i.le.8) Q(i) = s
     Qref = s
  enddo
  write(*,'(a,9f9.4)') " P10 heating error [%], 1 to 256 sub-steps:",100.0d0*(Q/Qref-1.0d0)
  s = log(abs(Q(0)/Qref-1.0d0)/abs(Q(8)/Qref-1.0d0))/log(256.0d0)
  call check("P10 mean order over 1 to 256 sub-steps in 0.9-1.05",s-0.975d0,0.075d0)
  s = log(abs(Q(7)/Qref-1.0d0)/abs(Q(8)/Qref-1.0d0))/log(2.0d0)
  call check("P10 order at the smallest step in 0.9-1.05",s-0.975d0,0.075d0)

  ! P11: direction of the energy transfer
  worst = 0.0d0
  do i=1,5000
     call random_zone(eint,T,rho,Gam,wn,SA)
     T = rndlog(1.0d0,30.0d0)
     x = rho/kom_amu_cgs
     call kom_gamma(ng,eint,T,0.8d0*x,0.2d0*x,1.0d0,kom_sigma0,2,Gam,bedge)
     bedge = 1.0d0
     Tn = T*rndlog(0.3d0,3.0d0)
     if (abs(Tn/T-1.0d0).lt.0.15d0) cycle
     do j=1,ng
        f0(j) = fermi(ecen(j)/Tn)
     enddo
     call kom_implicit(ng,w,h,theta,f0,T,Gam,bedge,rndlog(1.0d-8,5.0d-6)*clight,f,it,ierr)
     s = -sum(w*ecen*(f-f0))
     if ((s.gt.0.0d0).neqv.(Tn.gt.T)) worst(1) = worst(1)+1.0d0
  enddo
  call check("P11 matter heated if and only if T_nu > T",worst(1),0.0d0)
  call finish()

contains
  elemental real*8 function entr(y)
    real*8, intent(in) :: y
    real*8 :: z
    z = min(1.0d0,max(1.0d-300,y))
    entr = z*log(z)
    if (z.lt.1.0d-5) then              ! (1-z) ln(1-z) without cancellation
       entr = entr-z+0.5d0*z**2+z**3/6.0d0
    else if (z.lt.1.0d0) then
       entr = entr+(1.0d0-z)*log(1.0d0-z)
    endif
  end function entr
  real*8 function freeE(y)
    real*8, intent(in) :: y(ng)
    freeE = sum(w*(entr(y)+y*ecen/T))
  end function freeE
end program test_implicit
