!-*-f90-*-
subroutine turb_diff_terms

   use GR1D_module, only: x1, eps, ye, v_turb, alpha_turb, &
     alpha_turb_K, alpha_turb_e, alpha_turb_ye, dphidr, rhop, &
     pressp, v_turbp, qp, diff_term_eps, diff_term_ye, &
     diff_term_K, n1, ghosts1, rho, GR, Xp
   use Grad_module
   implicit none

   integer:: i
   real*8 :: Lambda_mixp, rfac
   real*8 :: D_turb_eps, D_turb_ye, D_turb_K
   real*8 :: eps_grad(n1), ye_grad(n1), v2_turb_grad(n1), vol_grad(n1)

   eps_grad = Gradient_int_p(eps,x1)
   vol_grad = Gradient_int_p(1.0d0/rho,x1)
   ye_grad = Gradient_int_p(ye,x1)
   v2_turb_grad = Gradient_int_p(v_turb**2,x1)
   
   !Implement the calculation of the diffusion terms
   do i=ghosts1+1,n1-ghosts1
      Lambda_mixp = alpha_turb * pressp(i) / (rhop(i) * dphidr(i))
      Lambda_mixp = min(Lambda_mixp,x1(i))
      
      ! Calculate diffusion coefficients as given in Couch et al. 2020 eqs. 29-31
      D_turb_eps = alpha_turb_e * v_turbp(i) * Lambda_mixp
      D_turb_ye = alpha_turb_ye * v_turbp(i) * Lambda_mixp
      D_turb_K = alpha_turb_K * v_turbp(i) * Lambda_mixp
   
      ! GR: gradients along proper length, d/dl = X^-1 d/dr (qp(:,1) = X W rho)
      rfac = qp(i,1)
      if (GR) rfac = qp(i,1) / Xp(i)
      ! energy in T ds form: d eps + P d(1/rho), zero in an isentropic layer
      diff_term_eps(i) = rfac * D_turb_eps * (eps_grad(i) + pressp(i)*vol_grad(i))
      diff_term_ye(i) = rfac * D_turb_ye * ye_grad(i)
      diff_term_K(i) = rfac * D_turb_K * v2_turb_grad(i)
   enddo 

end subroutine turb_diff_terms

subroutine turbulence_sources

   use GR1D_module, only: x1, GR, v_turb, omega2_BV, v1, &
     alpha_turb, dphidr, press, rho, n1, ghosts1, turb_source, &
     alp, X, shear, diss, buoy, sqrt_gamma, ishock
   use Grad_module
   implicit none

   integer i
   real*8 Lambda_mix
   real*8 v_grad(n1)
   
   v_grad = Gradient_5pts(v1,x1)
   
   !Implement the calculation of the diffusion terms
   do i=ghosts1+1,n1-ghosts1
      Lambda_mix = alpha_turb * press(i)/(rho(i)*dphidr(i))
      Lambda_mix = min(Lambda_mix, x1(i))
 
      shear(i) = - v_turb(i)**2 * v_grad(i)
      diss(i) = v_turb(i)**3 / Lambda_mix
      buoy(i) = v_turb(i) * omega2_BV(i) * Lambda_mix

      turb_source(i,3) = rho(i) * diss(i)
      turb_source(i,6) = rho(i)* (shear(i) + buoy(i) - diss(i))

      if (GR) then
          turb_source(i,3) = alp(i)*X(i)*turb_source(i,3)
          turb_source(i,6) = alp(i)*X(i)*turb_source(i,6)
      else
          turb_source(i,3) = sqrt_gamma(i)*turb_source(i,3)
          turb_source(i,6) = sqrt_gamma(i)*turb_source(i,6)
      endif
   enddo
 
end subroutine turbulence_sources

subroutine Brunt_Vaisala(dts)

   use GR1D_module, only: x1, v_turb, omega2_BV, GR, &
     alpha_turb, Lambda_MLT, v1, v, dphidr, press, rho, eps, cs2, &
     n1, ghosts1, alp, X, ishock, length_gf, &
     pns_bv_average, bv_window, rho_pns_1, rho_pns_2, rho_gf, bounce, omega2_BV_local, &
     bv_kernel, dK_turb_mask
   use Grad_module
   implicit none
   
   !local
   integer i 
   real*8 dts, K_old
   real*8 Lambda_mix, H_P, v_turb_seed, h
   real*8 rho_grad(n1), press_grad(n1), v_grad(n1)
   ! PNS window averaging (pns_bv_average, docs/STIR_master_dev.tex)
   real*8 frho(n1), rho_grad_e(n1), press_grad_e(n1), w_pns(n1)
   real*8 hw, rlo, rhi, rmin_w, rmax_w
   real*8, external :: tri_window_grad
   real*8 lnrho_grad(n1), lnP_grad(n1)
   
   if (GR) then
       rho_grad = Gradient_3pts(rho(:)*(1.0d0 + eps(:)),x1)
       press_grad = Gradient_3pts(press,x1)
       v_grad = Gradient_5pts(v,x1)
   else
       rho_grad = Gradient_3pts(rho,x1)
       press_grad = Gradient_3pts(press,x1)   
       v_grad = Gradient_5pts(v1,x1)
       
       !lnrho_grad = Gradient_3pts(log(rho),x1)
       !lnP_grad = Gradient_3pts(log(press),x1)
   endif

   ! PNS only: gradients across a window bv_window*Lambda, blended in by density
   w_pns(:) = 0.0d0
   if (pns_bv_average .and. bounce) then
      if (GR) then
         frho = rho(:)*(1.0d0 + eps(:))
      else
         frho = rho(:)
      endif
      rho_grad_e = rho_grad
      press_grad_e = press_grad
      rmin_w = x1(ghosts1+1)
      rmax_w = x1(n1-ghosts1)
      if (ishock(1).gt.2) rmax_w = min(rmax_w, x1(ishock(1)+ghosts1-3))
      do i=ghosts1+1,n1-ghosts1
         w_pns(i) = (log10(rho(i)/rho_gf) - log10(rho_pns_1)) / (log10(rho_pns_2) - log10(rho_pns_1))
         w_pns(i) = min(1.0d0, max(0.0d0, w_pns(i)))
         if (w_pns(i) .le. 0.0d0) cycle
         hw = 0.5d0*bv_window*min(alpha_turb*press(i)/(rho(i)*dphidr(i)), x1(i))
         if (GR) hw = hw / X(i)
         if (bv_kernel.eq.1) then
            ! triangle of half-width 2*hw = bv_window*Lambda, kept centred
            hw = min(2.0d0*hw, x1(i) - rmin_w, rmax_w - x1(i))
            rlo = x1(i) - hw
            rhi = x1(i) + hw
         else
            rlo = max(x1(i) - hw, rmin_w)
            rhi = min(x1(i) + hw, rmax_w)
         endif
         if (rhi - rlo .le. x1(i+1) - x1(i-1)) then
            w_pns(i) = 0.0d0
            cycle
         endif
         if (bv_kernel.eq.1) then
            rho_grad_e(i)   = (1.0d0-w_pns(i))*rho_grad(i) + w_pns(i)*tri_window_grad(frho, x1(i), hw)
            press_grad_e(i) = (1.0d0-w_pns(i))*press_grad(i) + w_pns(i)*tri_window_grad(press, x1(i), hw)
         else
            rho_grad_e(i)   = (1.0d0-w_pns(i))*rho_grad(i) &
                 + w_pns(i)*(interp_at(frho,rhi,i) - interp_at(frho,rlo,i))/(rhi - rlo)
            press_grad_e(i) = (1.0d0-w_pns(i))*press_grad(i) &
                 + w_pns(i)*(interp_at(press,rhi,i) - interp_at(press,rlo,i))/(rhi - rlo)
         endif
      enddo
   endif
   
   do i=ghosts1+1,n1-ghosts1
       
      if (GR) then
          h = 1.0d0 + eps(i) + press(i)/rho(i)
          
          omega2_BV(i) = alp(i)**2/(rho(i)*h*X(i)**2)* &
                (dphidr(i) - v1(i)* v_grad(i)) * &
                (rho_grad(i) - press_grad(i)/cs2(i))
      else
          omega2_BV(i) = (dphidr(i) - v(i)* v_grad(i))/rho(i)* &
                (rho_grad(i) - press_grad(i)/cs2(i))
      endif

      if (pns_bv_average) then
         omega2_BV_local(i) = omega2_BV(i)
         if (w_pns(i) .gt. 0.0d0) then
            if (GR) then
               omega2_BV(i) = alp(i)**2/(rho(i)*h*X(i)**2)* &
                    (dphidr(i) - v1(i)* v_grad(i)) * &
                    (rho_grad_e(i) - press_grad_e(i)/cs2(i))
            else
               omega2_BV(i) = (dphidr(i) - v(i)* v_grad(i))/rho(i)* &
                    (rho_grad_e(i) - press_grad_e(i)/cs2(i))
            endif
         endif
      endif
      
      H_P = press(i)/(rho(i)*dphidr(i))
      Lambda_mix = alpha_turb * H_P
      Lambda_mix = min(Lambda_mix,x1(i))

      Lambda_MLT(i) = Lambda_mix !store for ouptut

      if (omega2_BV(i) .gt. 0.0d0) then
          v_turb_seed = dts*omega2_BV(i)*Lambda_mix
          v_turb(i) = max(v_turb(i),v_turb_seed)
      endif

      K_old = v_turb(i)**2
      if ( x1(i) / length_gf .lt. 5.0d5 ) v_turb(i) = 0.0d0

      ! force covective velocity to be zero in the 5 points stencil around the shock,
      ! i.e. do not convect through the shock (ishock is meaningful only after bounce)
      if (bounce .and. ishock(1)-2 <= i-ghosts1 .and. i-ghosts1 <= ishock(1)+2) v_turb(i) = 0.0d0
      ! energy removed by the masks goes back to the gas (Step)
      dK_turb_mask(i) = K_old - v_turb(i)**2

   enddo

contains

   ! f linearly interpolated between cell centres at radius r (search from zone i0)
   real*8 function interp_at(f, r, i0)
      real*8, intent(in) :: f(n1), r
      integer, intent(in) :: i0
      integer :: k
      k = i0
      do while (k .gt. ghosts1+1 .and. x1(k) .gt. r)
         k = k - 1
      enddo
      do while (k .lt. n1-ghosts1-1 .and. x1(k+1) .lt. r)
         k = k + 1
      enddo
      interp_at = f(k) + (f(k+1) - f(k)) * (r - x1(k)) / (x1(k+1) - x1(k))
   end function interp_at

end subroutine Brunt_Vaisala

! Integral of the piecewise-linear interpolant of f (cell centres x1) from a to b, a <= b
real*8 function pl_integral(f, a, b)
   use GR1D_module, only: n1, ghosts1, x1
   implicit none
   real*8, intent(in) :: f(n1), a, b
   integer :: k
   real*8 :: xa, xb, fa, fb
   pl_integral = 0.0d0
   do k=ghosts1+1,n1-ghosts1-1
      xa = max(a, x1(k))
      xb = min(b, x1(k+1))
      if (xb .le. xa) cycle
      fa = f(k) + (f(k+1)-f(k))*(xa - x1(k))/(x1(k+1) - x1(k))
      fb = f(k) + (f(k+1)-f(k))*(xb - x1(k))/(x1(k+1) - x1(k))
      pl_integral = pl_integral + 0.5d0*(fa + fb)*(xb - xa)
   enddo
end function pl_integral

! Triangular-weight average of df/dr over [r-h, r+h]:
! (<f>_+ - <f>_-)/h with <f>_+- the means over the outer/inner half windows
real*8 function tri_window_grad(f, r, h)
   use GR1D_module, only: n1
   implicit none
   real*8, intent(in) :: f(n1), r, h
   real*8, external :: pl_integral
   tri_window_grad = (pl_integral(f, r, r+h) - pl_integral(f, r-h, r)) / h**2
end function tri_window_grad
