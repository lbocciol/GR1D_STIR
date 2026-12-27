! P12, P13, P14: couplings, high-energy correction, anisotropy, grid
program test_couplings
  use test_utils
  implicit none
  real*8 :: w(ng12),h(ng12-1),eint(ng12-1),theta(ng12-1),ecen(ng12),Gam(ng12-1),wn(ng12-1),bedge(ng12-1)
  real*8 :: c1,dN,a,b,aH,aK,nn,np,SA,f(ng12),hf(ng12),chi(ng12),e2(2),G2(2),w2(2),m,s
  integer :: i,iN

  call grid12(w,h,eint,theta,ecen)
  call check("sigma0 = 1.124d-44",kom_sigma0/1.124d-44-1.0d0,2.0d-4)

  call kom_couplings(1,1.0d0,c1,dN,a,b,aH,aK)
  call check("P14 V^2+5A^2 (n)",c1-2.2734d0,1.0d-4)
  call check("P14 delta (n)",dN+0.1057d0,1.0d-4)
  call check("P14 aH+aK (n)",aH+aK-1.0d0,1.0d-14)
  call check("P12 icorr 1 zero at 173 MeV (n)",kom_mnuc/a-173.0d0,0.6d0)
  call kom_couplings(2,1.0d0,c1,dN,a,b,aH,aK)
  call check("P14 V^2+5A^2 (p)",c1-2.0248d0,1.0d-4)
  call check("P14 delta (p)",dN+0.3318d0,1.0d-4)
  call check("P14 aH+aK (p)",aH+aK-1.0d0,1.0d-14)
  call check("P12 icorr 1 zero at 168 MeV (p)",kom_mnuc/a-168.0d0,0.6d0)

  ! P12: sign of the corrected Gamma. Edges at 160 and 340 MeV, T -> 0
  e2 = (/160.0d0,340.0d0/)
  do iN=1,2
     nn = merge(1.0d34,0.0d0,iN.eq.1); np = 1.0d34-nn
     call kom_gamma(3,e2,0.01d0,nn,np,1.0d0,kom_sigma0,2,G2,w2)
     call check_true("P12 icorr 2 positive to 340 MeV",all(G2.gt.0.0d0))
     call kom_gamma(3,e2,0.01d0,nn,np,1.0d0,kom_sigma0,1,G2,w2)
     call check_true("P12 icorr 1 positive at 160, floored to 0 at 340 MeV",G2(1).gt.0.0d0.and.G2(2).eq.0.0d0)
     call check_true("P12 no NaN in the neutron share when floored",all(w2.ge.0.0d0.and.w2.le.1.0d0))
  enddo
  ! first order of icorr 2 is icorr 1
  e2 = (/0.5d0,1.0d0/)
  call kom_gamma(3,e2,0.05d0,1.0d34,0.0d0,1.0d0,kom_sigma0,0,G2,w2); m = G2(2)
  call kom_gamma(3,e2,0.05d0,1.0d34,0.0d0,1.0d0,kom_sigma0,1,G2,w2); s = G2(2)/m-1.0d0
  call kom_gamma(3,e2,0.05d0,1.0d34,0.0d0,1.0d0,kom_sigma0,2,G2,w2)
  call check("P12 icorr 2 = icorr 1 at first order",(G2(2)/m-1.0d0)/s-1.0d0,1.0d-2)
  call check("Gamma = eps^6/m sigma0 (V^2+5A^2) n",m/(1.0d34*kom_sigma0*2.2734d0/kom_mnuc)-1.0d0,1.0d-4)

  ! P13: blocking
  call kom_gamma(ng12,eint,3.0d0,3.0d33,2.0d33,1.0d0,kom_sigma0,2,Gam,wn)
  f = 1.0d-3
  hf = 0.0d0; chi = 1.0d0/3.0d0
  call kom_blocking(ng12,f,hf,chi,1.0d0,wn,bedge)
  call check("P13 b = 1 for an isotropic distribution",maxval(abs(bedge-1.0d0)),1.0d-12)
  f = 0.0d0
  hf = 1.0d0; chi = 1.0d0
  call kom_blocking(ng12,f,hf,chi,1.0d0,wn,bedge)
  call check("P13 b = 0 for a beam",maxval(abs(bedge)),1.0d-12)
  f = 1.0d0; chi = 1.0d0/3.0d0
  call kom_blocking(ng12,f,hf,chi,1.0d0,wn,bedge)
  call check("P13 b = 1 for full groups, whatever the flux handed over",maxval(abs(bedge-1.0d0)),1.0d-12)

  ! suppression switch
  call kom_nucleons(1.0d10,3.0d0,0.2d0,0.8d0,0.2d0,0,nn,np,SA)
  call check_true("suppression off: SA = 1",SA.eq.1.0d0)
  call check("densities: rho X/amu",nn/(0.8d0*1.0d10/kom_amu_cgs)-1.0d0,1.0d-14)
  do i=1,2
     call kom_nucleons(1.0d9,5.0d0,0.2d0,0.8d0,0.0d0,1,nn,np,SA)
     call check_true("suppression on, no protons: no NaN",np.eq.0.0d0.and.nn.gt.0.0d0.and.SA.le.1.0d0)
     if (i.eq.1) call check("suppression on: vanishes at low density",nn/(0.8d0*1.0d9/kom_amu_cgs)*SA-1.0d0,1.0d-3)
  enddo
  call finish()
end program test_couplings
