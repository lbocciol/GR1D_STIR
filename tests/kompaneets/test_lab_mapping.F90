! C1-C3: fluid frame to lab frame
program test_lab_mapping
  use test_utils
  implicit none
  integer, parameter :: ng = 6
  real*8, dimension(ng) :: E,F,J,dJ,p,dE,dF,Jst,ff,eps,En,Fn,nw
  real*8 :: W,v,X,worst(8),x1
  integer :: i,g,ng1,nscal,nguard,nfree
  logical :: ok
  call seed_rng()
  worst = 0.0d0; nguard = 0; nfree = 0; nscal = 0
  do i=1,100000
     X = rnd(1.0d0,1.5d0)
     v = rnd(-0.5d0,0.5d0)
     W = 1.0d0/sqrt(1.0d0-v**2)
     do g=1,ng
        eps(g) = 3.0d0*2.0d0**(g-1)
        E(g) = rndlog(1.0d-20,1.0d0)
        ff(g) = rnd(-1.0d0,1.0d0)
        if (rnd(0.0d0,1.0d0).lt.0.2d0) ff(g) = sign(1.0d0,ff(g))
     enddo
     F = ff*X*E
     p = 1.0d0/3.0d0+2.0d0/3.0d0*ff**2       ! Eddington factor over X^2
     J = W**2*(E-2.0d0*v*F/X+p*v**2*E)
     do g=1,ng                               ! conserves sum(J/eps), J* > 0
        Jst(g) = J(g)*rndlog(1.0d-3,1.0d3)
        if (mod(i,3).eq.0) Jst(g) = J(g)*rnd(0.9d0,1.1d0)
     enddo
     Jst = Jst*sum(J/eps)/sum(Jst/eps)

     ! C1: at rest
     dJ = Jst-J
     call kom_fluid_to_lab(ng,eps,E,F,J,dJ,1.0d0,0.0d0,X,dE,dF,ng1,ok)
     do g=1,ng
        if (ng1.eq.0.and.(dE(g).ne.dJ(g).or.dF(g).ne.0.0d0)) worst(1) = worst(1)+1.0d0
     enddo

     call kom_fluid_to_lab(ng,eps,E,F,J,dJ,W,v,X,dE,dF,ng1,ok)
     nguard = nguard+ng1
     if (.not.ok) nscal = nscal+1
     En = E+dE; Fn = F+dF
     if (.not.all(En.gt.0.0d0)) worst(3) = worst(3)+1.0d0
     worst(7) = max(worst(7),maxval((abs(Fn)/X-En)/(En+E)))
     ! number density in the lab frame: W (E - v F/X)/eps, conserved in total also with the safeguard
     nw = E+abs(v*F/X)+abs(dE)+abs(v*dF/X)
     worst(6) = max(worst(6),abs(sum((dE-v*dF/X)/eps))/sum(nw/eps))
     ! without any safeguard in the zone every group changes by W dJ/eps
     if (ng1.eq.0) worst(2) = max(worst(2),maxval(abs(dE-v*dF/X-dJ)/nw))
     do g=1,ng
        if (abs(dE(g)-W**2*dJ(g)).le.1.0d-14*abs(dE(g)).and.abs(dF(g)-X*W**2*v*dJ(g)).le.1.0d-14*abs(dF(g))) then
           nfree = nfree+1
           ! J from the new moments with the old Eddington factor
           x1 = W**2*(En(g)-2.0d0*v*Fn(g)/X+p(g)*v**2*En(g))
           worst(4) = max(worst(4),abs(x1-J(g)-dJ(g)-(p(g)-v**2)*v**2*W**4*dJ(g))/(E(g)+abs(dE(g))))
        endif
     enddo
  enddo
  write(*,*) "groups without and with the safeguard:",nfree,nguard,"; states that could not be changed:",nscal
  call check("C1 v = 0: dE = dJ, dF = 0",worst(1),0.0d0)
  call check("C2 number density changes by W dJ/eps in every group",worst(2),1.0d-13)
  call check("C3 E > 0",worst(3),0.0d0)
  call check("C3 |F| <= X E, up to rounding of the old and new E",max(worst(7),0.0d0),1.0d-15)
  call check("C3 mismatch of J is (p-v^2) v^2 W^4 dJ",worst(4),3.0d-14)
  call check("C3 total number conserved, also with the safeguard",worst(6),1.0d-13)
  call check("C3 fraction of these extreme states that could not be changed",dble(nscal)/1.0d5,1.0d-2)
  call check_true("both branches used",nfree.gt.1000.and.nguard.gt.1000)
  call finish()
end program test_lab_mapping
