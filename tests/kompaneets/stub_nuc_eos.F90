! stand-ins for the opacity table module and the EOS call used by M1_Kompaneets
module nulibtable
  implicit none
  real*8, allocatable :: nulibtable_energies(:),nulibtable_etop(:),nulibtable_ebottom(:)
end module nulibtable

subroutine nuc_eos_full(xrho,xtemp,xye,xenr,xprs,xent,xcs2,xdedt,xdpderho,xdpdrhoe,xxa,xxh,xxn,xxp, &
     xabar,xzbar,xmu_e,xmu_n,xmu_p,xmuhat,keytemp,keyerr,rfeps)
  implicit none
  real*8, intent(in) :: xrho,xye,rfeps
  real*8, intent(inout) :: xtemp,xenr,xent
  real*8, intent(out) :: xprs,xcs2,xdedt,xdpderho,xdpdrhoe,xxa,xxh,xxn,xxp,xabar,xzbar,xmu_e,xmu_n,xmu_p,xmuhat
  integer, intent(in) :: keytemp
  integer, intent(out) :: keyerr
  if (keytemp.ne.1) stop "stub EOS: expected keytemp = 1"
  if (xrho.le.0.0d0.or.xtemp.le.0.0d0.or.rfeps.le.0.0d0) stop "stub EOS: bad input"
  keyerr = 0
  xenr = 0.0d0; xprs = 0.0d0; xent = 0.0d0; xcs2 = 0.0d0; xdedt = 0.0d0; xdpderho = 0.0d0; xdpdrhoe = 0.0d0
  xxa = 0.05d0; xxh = 0.05d0; xabar = 60.0d0; xzbar = 28.0d0
  xmu_e = 0.0d0; xmu_n = 0.0d0; xmu_p = 0.0d0; xmuhat = 0.0d0
  xxn = 0.9d0*(1.0d0-xye)
  xxp = 0.9d0*xye
end subroutine nuc_eos_full
