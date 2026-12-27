! P1 (flux), P6 and the paper tests A1-A6, A8-A11 with the Fortran kernels; reference data from ref_kompaneets.py
program test_flux
  use test_utils
  implicit none
  real*8, parameter :: Dil = 1.0d0-0.916515138991168d0   ! 1-sqrt(1-0.4^2)
  real*8 :: w(ng12),h(ng12-1),eint(ng12-1),theta(ng12-1),ecen(ng12),f(ng12),Gam(ng12-1),bedge(ng12-1)
  real*8 :: ghat(ng12-1),ez(ng12-1),Flx(ng12-1),F2(ng12-1),T,eta,rho,worst,gross
  ! plan, table of Part 6 (A4): T, T_nu, exact, fine 0/1/2, log12 0/1/2, GR1D 0/1/2
  real*8, parameter :: tab(12,9) = reshape((/ &
       1.d0,3.5d0,1.1985d18, 12.69d0,-1.36d0,0.13d0, 13.08d0,-1.03d0,0.47d0, 15.47d0,1.06d0,2.59d0, &
       1.d0,4.5d0,7.2984d18, 16.94d0,-2.42d0,0.16d0, 17.35d0,-2.09d0,0.50d0, 19.83d0,-0.02d0,2.63d0, &
       1.d0,5.5d0,3.0160d19, 21.24d0,-3.79d0,0.19d0, 21.61d0,-3.48d0,0.50d0, 24.26d0,-1.41d0,2.68d0, &
       2.d0,3.5d0,7.3580d17, 10.80d0,-0.98d0,0.23d0, 11.20d0,-0.63d0,0.58d0, 13.50d0,1.42d0,2.66d0, &
       2.d0,4.5d0,5.3168d18, 15.04d0,-1.90d0,0.31d0, 15.45d0,-1.56d0,0.65d0, 17.87d0,0.50d0,2.76d0, &
       2.d0,5.5d0,2.3887d19, 19.33d0,-3.13d0,0.38d0, 19.70d0,-2.81d0,0.70d0, 22.29d0,-0.74d0,2.86d0, &
       3.d0,3.5d0,2.5742d17,  8.74d0,-0.64d0,0.28d0,  9.18d0,-0.25d0,0.67d0, 11.25d0,1.62d0,2.56d0, &
       3.d0,4.5d0,3.2698d18, 13.11d0,-1.43d0,0.40d0, 13.52d0,-1.08d0,0.76d0, 15.85d0,0.94d0,2.82d0, &
       3.d0,5.5d0,1.7413d19, 17.40d0,-2.52d0,0.52d0, 17.78d0,-2.20d0,0.84d0, 20.30d0,-0.14d0,2.98d0/),(/12,9/))
  ! Table I without lambda, with lambda, coarse; Table II exact, with lambda
  real*8, parameter :: t1(3,9) = reshape((/13.1d0,-1.0d0,-0.7d0,17.3d0,-2.1d0,-1.8d0,21.6d0,-3.4d0,-3.3d0, &
       10.9d0,-0.8d0,-0.5d0,15.2d0,-1.8d0,-1.5d0,19.5d0,-3.0d0,-2.8d0,8.8d0,-0.6d0,-0.2d0,13.2d0,-1.4d0,-1.0d0, &
       17.5d0,-2.4d0,-2.3d0/),(/3,9/))
  real*8, parameter :: t2(2,9) = reshape((/1.20d18,1.18d18,7.29d18,7.14d18,3.01d19,2.91d19,7.36d17,7.30d17, &
       5.32d18,5.23d18,2.39d19,2.32d19,2.58d17,2.56d17,3.27d18,3.23d18,1.74d19,1.70d19/),(/2,9/))
  real*8 :: refT(11),refTn(11),refQ(11),err(3,3),d1,d2,d3,d4,SA,Q
  integer :: i,j,ig,ic,ios,k

  call grid12(w,h,eint,theta,ecen)
  call seed_rng()

  ! P1: Fermi-Dirac at the matter temperature
  worst = 0.0d0
  do i=1,2000
     call random_zone(eint,T,rho,Gam,bedge,SA)
     bedge = 1.0d0
     eta = rnd(-50.0d0,50.0d0)
     do j=1,ng12
        f(j) = fermi(ecen(j)/T-eta)
     enddo
     call kom_edge_rates(ng12,h,theta,f,T,Gam,ghat,ez)
     call kom_flux(ng12,f,ghat,ez,bedge,Flx)
     do j=1,ng12-1
        ! rounding of f itself is amplified by the exponent: |x| machine eps
        gross = ghat(j)*f(j+1)*max(1.0d0,abs(ecen(j+1)/T-eta),abs(ecen(j)/T-eta))
        if (f(j+1).gt.1.0d-90.and.gross.gt.0.0d0) worst = max(worst,abs(Flx(j))/gross)
     enddo
  enddo
  call check("P1 zero flux for FD at T, in machine eps",worst/epsilon(1.0d0),4.0d0)

  ! P6: b = 0
  bedge = 0.0d0
  T = 4.0d0
  call random_zone(eint,d1,rho,Gam,Flx,SA)
  f = exp(-ecen/T)
  call kom_edge_rates(ng12,h,theta,f,T,Gam,ghat,ez)
  call kom_flux(ng12,f,ghat,ez,bedge,Flx)
  call check("P6 b = 0: zero flux for exp(-eps/T)",maxval(abs(Flx)/(ghat*f(2:))),1.0d-13)
  call kom_flux(ng12,3.0d0*f+0.01d0,ghat,ez,bedge,Flx)
  call kom_flux(ng12,0.0d0*f+0.01d0,ghat,ez,bedge,F2)
  call check("P6 b = 0: flux is linear in f",maxval(abs(Flx-F2)/(ghat*0.01d0)),1.0d-13)
  do j=1,ng12
     f(j) = fermi(ecen(j)/T-3.0d0)
  enddo
  call kom_edge_rates(ng12,h,theta,f,T,Gam,ghat,ez)
  call kom_flux(ng12,f,ghat,ez,bedge,Flx)
  call check_true("P6 b = 0: FD with eta = 3 is not stationary",maxval(abs(Flx)/(ghat*f(2:))).gt.0.1d0)

  ! A1-A6
  open(10,file="reference/heating.dat",status="old")
  read(10,*)
  do i=1,11
     read(10,*) refT(i),refTn(i),refQ(i)
  enddo
  close(10)
  do i=1,9
     do ig=1,3
        do ic=0,2
           call heating(refT(i),refTn(i),ig,ic,Q)
           err(ic+1,ig) = 100.0d0*(Q/refQ(i)-1.0d0)
        enddo
     enddo
     write(*,'(a,2f5.1)') "T, T_nu =",refT(i),refTn(i)
     call check("  A1 Table I without lambda [points]",err(1,1)-t1(1,i),0.6d0)
     call check("  A2 Table I with lambda [points]",err(2,1)-t1(2,i),0.6d0)
     call check("  A3 Table I coarse bins [points]",err(2,2)-t1(3,i),0.5d0)
     call check("  A4 all errors as in the plan [points]", &
          maxval(abs(reshape(err,(/9/))-tab(4:12,i))),0.05d0)
     call check("  A5 GR1D grid, default correction [%]",err(3,3),4.0d0)
     call check("  A6 Table II, exact",refQ(i)/t2(1,i)-1.0d0,0.01d0)
     call check("  A6 Table II, with lambda",refQ(i)*(1.0d0+err(2,1)/100.0d0)/t2(2,i)-1.0d0,0.01d0)
  enddo

  ! A10, A11: Gaussians
  do i=10,11
     do ig=1,3
        do ic=1,2
           call heating(refT(i),refTn(i),ig,ic,Q)
           err(ic+1,ig) = 100.0d0*(Q/refQ(i)-1.0d0)
        enddo
     enddo
     write(*,'(a,f5.1)') "Gaussian, eps0 =",-refTn(i)
     call check("  A10 fine grid, icorr 1 [%]",err(2,1),2.0d0)
     call check("  A10 fine grid, icorr 2 [%]",err(3,1),4.0d0)
     call check("  A11 log12, icorr 1 [points]",err(2,2)-merge(-12.2d0,-21.7d0,i.eq.10),0.1d0)
     call check("  A11 GR1D, icorr 1 [points]",err(2,3)-merge(-15.7d0,-21.4d0,i.eq.10),0.1d0)
  enddo

  ! A8, A9
  call figure(1.0d0,5.5d0,1,1,1.3d0*0.058d0,1.0d99)
  call figure(3.0d0,3.5d0,1,1,1.3d0*0.007d0,1.0d99)
  call figure(1.0d0,5.5d0,1,2,1.3d0*0.040d0,1.0d99)
  call figure(3.0d0,3.5d0,1,2,1.3d0*0.005d0,1.0d99)
  call figure(1.0d0,5.5d0,2,1,1.3d0*0.06d0,1.3d0*0.06d0)
  call figure(3.0d0,3.5d0,2,1,1.3d0*0.007d0,1.3d0*0.007d0)
  call figure(1.0d0,5.5d0,3,2,1.3d0*0.045d0,1.3d0*0.082d0)
  call figure(3.0d0,3.5d0,3,2,1.3d0*0.011d0,1.3d0*0.017d0)
  call finish()

contains

  ! ig = 1 fine (4000 bins), 2 log12, 3 GR1D, 4 the 60 bins of Fig. 2. Tn < 0: Gaussian at -Tn
  subroutine edge_fluxes(T, Tn, ig, ic, n, eb, dx, Fl)
    real*8, intent(in) :: T, Tn
    integer, intent(in) :: ig, ic
    integer, intent(out) :: n
    real*8, allocatable, intent(out) :: eb(:), dx(:), Fl(:)
    real*8, allocatable :: b(:),c(:),ff(:),ww(:),th(:),G(:),wn(:),gh(:),ez(:),bl(:)
    real*8 :: dens, emax
    integer :: m
    n = 12
    if (ig.eq.1) n = 4000
    if (ig.eq.4) n = 60
    allocate(b(n+1),c(n),ff(n),ww(n),dx(n-1),eb(n-1),th(n-1),G(n-1),wn(n-1),gh(n-1),ez(n-1),bl(n-1),Fl(n-1))
    if (ig.eq.3) then
       b(1:12) = bot12; b(13) = top12(12)
    else if (ig.eq.2) then
       do m=1,13
          b(m) = 2.0d0*60.0d0**((m-1)/12.0d0)
       enddo
    else
       emax = 60.0d0
       if (ig.eq.1) emax = merge(45.0d0*Tn,45.0d0-Tn,Tn.gt.0.0d0)
       do m=1,n+1
          b(m) = emax*(m-1)/dble(n)
       enddo
    endif
    c = 0.5d0*(b(1:n)+b(2:n+1))
    if (ig.eq.2) c = sqrt(b(1:n)*b(2:n+1))
    do m=1,n
       if (Tn.gt.0.0d0) then
          ff(m) = Dil*fermi(c(m)/Tn)
       else
          ff(m) = 0.5d0*exp(-(c(m)+Tn)**2/50.0d0)
       endif
    enddo
    dens = 1.0d10/(kom_mnuc*mev_erg/clight**2)
    call kom_grid(n,b(1:n),b(2:n+1),c,ww,dx,eb,th)
    call kom_gamma(n,eb,T,0.8d0*dens,0.2d0*dens,1.0d0,sigma0_paper,ic,G,wn)
    bl = 1.0d0
    call kom_edge_rates(n,dx,th,ff,T,G,gh,ez)
    call kom_flux(n,ff,gh,ez,bl,Fl)
    Fl = Fl*clight
  end subroutine edge_fluxes

  subroutine heating(T, Tn, ig, ic, Q)       ! erg/g/s
    real*8, intent(in) :: T, Tn
    integer, intent(in) :: ig, ic
    real*8, intent(out) :: Q
    real*8, allocatable :: eb(:), dx(:), Fl(:)
    integer :: n
    call edge_fluxes(T,Tn,ig,ic,n,eb,dx,Fl)
    Q = 4.0d0*kom_pi/(2.0d0*kom_pi*kom_hbarc)**3*sum(Fl*dx)*mev_erg/1.0d10
  end subroutine heating

  subroutine figure(T, Tn, iref, ic, tol1, tol2)   ! iref: grid number in flux.dat
    real*8, intent(in) :: T, Tn, tol1, tol2
    integer, intent(in) :: iref, ic
    real*8, allocatable :: eb(:), dx(:), Fl(:), Fe(:), dn(:), dne(:)
    character(60) :: tag
    integer :: n
    call edge_fluxes(T,Tn,merge(4,iref,iref.eq.1),ic,n,eb,dx,Fl)
    allocate(Fe(n-1),dn(n),dne(n))
    k = 0
    open(10,file="reference/flux.dat",status="old")
    read(10,*)
    do
       read(10,*,iostat=ios) d1,d2,j,d3,d4
       if (ios.ne.0) exit
       if (d1.eq.T.and.d2.eq.Tn.and.j.eq.iref) then
          k = k+1
          Fe(k) = d4
          if (abs(d3-eb(k)).gt.1.0d-5*d3) stop "test_flux: reference grid differs"
       endif
    enddo
    close(10)
    if (k.ne.n-1) stop "test_flux: reference incomplete"
    write(tag,'(a,i3,a,f4.1,a,f4.1,a,i1)') merge("A8 n","A9 n",iref.eq.1),n," T",T," T_nu",Tn," icorr ",ic
    call check(trim(tag)//": edge flux",maxval(abs(Fl-Fe))/maxval(Fe),tol1)
    dn(1) = Fl(1); dn(2:n-1) = Fl(2:)-Fl(:n-2); dn(n) = -Fl(n-1)
    dne(1) = Fe(1); dne(2:n-1) = Fe(2:)-Fe(:n-2); dne(n) = -Fe(n-1)
    if (tol2.lt.1.0d0) call check(trim(tag)//": number per bin",maxval(abs(dn-dne))/maxval(abs(dne)),tol2)
  end subroutine figure

end program test_flux
