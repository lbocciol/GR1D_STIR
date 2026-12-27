! reads "rho T ye xn xp eps" lines, writes the transport opacity [cm^-1] without and with suppression
program kappa_cli
  use kompaneets_kernels
  implicit none
  real*8 :: rho,T,ye,xn,xp,e,nn,np,SA,k(0:1),c(2),d1,d2,d3,d4,d5
  integer :: i,ios
  do
     read(*,*,iostat=ios) rho,T,ye,xn,xp,e
     if (ios.ne.0) exit
     do i=0,1
        call kom_nucleons(rho,T,ye,xn,xp,i,nn,np,SA)
        call kom_couplings(1,SA,c(1),d1,d2,d3,d4,d5)
        call kom_couplings(2,SA,c(2),d1,d2,d3,d4,d5)
        k(i) = kom_sigma0*e**2*(c(1)*nn+c(2)*np)
     enddo
     write(*,'(1p,2e20.12)') k
  enddo
end program kappa_cli
