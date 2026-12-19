!-*-f90-*-
subroutine turb_diff_terms

   use GR1D_module, only: x1, eps, ye, v_turb, alpha_turb, &
     alpha_turb_K, alpha_turb_e, alpha_turb_ye, dphidr, rhop, &
     pressp, v_turbp, qp, diff_term_eps, diff_term_ye, &
     diff_term_K, n1, ghosts1, rho, GR, Xp, lambda_cap_r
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
      if (lambda_cap_r) Lambda_mixp = min(Lambda_mixp,x1(i))
      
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

   ! docs/STIR_master_dev.tex, Secs. 2-3. Buoyancy is free (not paid by the gas),
   ! dissipation goes to the gas, production is paid by the gas.
   use GR1D_module, only: x1, GR, v_turb, omega2_BV, v1, v, &
     alpha_turb, dphidr, press, rho, n1, ghosts1, turb_source, &
     alp, X, shear, diss, buoy, sqrt_gamma, ishock, c_turb, turb_production, &
     length_gf, turb_rate, lambda_cap_r, rho_buoy_max, rho_gf
   use Grad_module
   implicit none

   integer i
   real*8 Lambda_mix, Lambda_diss, w_prod, w_bd, geo
   real*8 vel(n1), v_grad(n1)

   ! one velocity: v in GR, v1 in Newtonian
   if (GR) then
      vel = v
   else
      vel = v1
   endif
   v_grad = Gradient_5pts(vel,x1)
   ! tangential stress over radial stress, (R_tt + R_pp)/R_rr
   geo = (1.0d0 - c_turb)/c_turb

   do i=ghosts1+1,n1-ghosts1
      Lambda_mix = alpha_turb * press(i)/(rho(i)*dphidr(i))
      if (lambda_cap_r) Lambda_mix = min(Lambda_mix, x1(i))

      ! production -[R_rr dv/dr + (R_tt + R_pp) v/r] per unit mass
      if (turb_production.eq.1) then
         shear(i) = - v_turb(i)**2 * (v_grad(i) + geo*vel(i)/x1(i))
      else
         shear(i) = 0.0d0
      endif
      ! stable layers: dissipation length limited to v_t/sqrt(-omega^2)
      ! (Sasaki & Takiwaki 2024, eq. 20)
      Lambda_diss = Lambda_mix
      if (omega2_BV(i) .lt. 0.0d0 .and. v_turb(i) .gt. 0.0d0) &
           Lambda_diss = max(min(Lambda_mix, v_turb(i)/sqrt(-omega2_BV(i))), 1.0d-10*length_gf)
      diss(i) = v_turb(i)**3 / Lambda_diss
      turb_rate(i) = v_turb(i) / Lambda_diss
      buoy(i) = v_turb(i) * omega2_BV(i) * Lambda_mix
      if (rho(i) .gt. rho_buoy_max*rho_gf) buoy(i) = 0.0d0

      ! metric weights: production carries the flux weight alpha/X (it is the
      ! P_t work done through the fluxes), buoyancy and dissipation alpha X
      if (GR) then
         w_prod = alp(i)/X(i)
         w_bd   = alp(i)*X(i)
      else
         w_prod = sqrt_gamma(i)
         w_bd   = sqrt_gamma(i)
      endif

      turb_source(i,6) = w_prod*rho(i)*shear(i) + w_bd*rho(i)*(buoy(i) - diss(i))
      ! the gas gets the dissipation and pays for the production (the flux P_t v
      ! already gives it that work); the buoyancy is free
      turb_source(i,3) = w_bd*rho(i)*diss(i) - w_prod*rho(i)*shear(i)

      ! geometric momentum source of the tangential stresses, rho (R_tt + R_pp)/r,
      ! as the gas term 2 alpha P/(X r) in press_sources
      if (GR) then
         turb_source(i,2) = geo*rho(i)*v_turb(i)**2 * alp(i)/(X(i)*x1(i))
      else
         turb_source(i,2) = geo*rho(i)*v_turb(i)**2 * sqrt_gamma(i)/x1(i)
      endif
   enddo
 
end subroutine turbulence_sources

subroutine Brunt_Vaisala(dts)

   use GR1D_module, only: x1, v_turb, omega2_BV, GR, &
     alpha_turb, Lambda_MLT, v1, v, dphidr, press, rho, eps, cs2, &
     n1, ghosts1, alp, X, ishock, length_gf, &
     pns_bv_average, rho_gf, bounce, dK_turb_mask, &
     bv_abs_geff, lambda_cap_r, rho_buoy_max
   use Grad_module
   implicit none
   
   !local
   integer i 
   real*8 dts
   real*8 Lambda_mix, H_P, h
   real*8 rho_grad(n1), press_grad(n1), v_grad(n1)
   real*8 bv_pref(n1)   ! omega2_BV = bv_pref * (rho_grad - press_grad/cs2)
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

   do i=ghosts1+1,n1-ghosts1
       
      ! one velocity: v and dv/dr in GR, v1 and dv1/dr in Newtonian runs
      ! (the sign of the advective term is as in Couch et al. 2020, under review)
      if (GR) then
          h = 1.0d0 + eps(i) + press(i)/rho(i)
          
          bv_pref(i) = alp(i)**2/(rho(i)*h*X(i)**2)* &
                merge(abs(dphidr(i) - v(i)*v_grad(i)), dphidr(i) - v(i)*v_grad(i), bv_abs_geff)
      else
          bv_pref(i) = merge(abs(dphidr(i) - v1(i)*v_grad(i)), dphidr(i) - v1(i)*v_grad(i), bv_abs_geff)/rho(i)
      endif
      omega2_BV(i) = bv_pref(i) * (rho_grad(i) - press_grad(i)/cs2(i))
   enddo

   ! PNS only: average omega2_BV over a few zones in the PNS convective region
   if (pns_bv_average) call Brunt_Vaisala_PNS_averaging(rho_grad, press_grad, bv_pref)

   do i=ghosts1+1,n1-ghosts1

      H_P = press(i)/(rho(i)*dphidr(i))
      Lambda_mix = alpha_turb * H_P
      if (lambda_cap_r) Lambda_mix = min(Lambda_mix,x1(i))

      Lambda_MLT(i) = Lambda_mix !store for ouptut

      ! masks: no turbulence for r < 5 km, nor in the 5-point stencil around the shock,
      ! i.e. do not convect through the shock (ishock is meaningful only after bounce).
      ! A masked zone gets no seed; the turbulent energy evolved into it is removed
      ! and goes back to the gas (Step). Elsewhere the seed is free (buoyancy).
      dK_turb_mask(i) = 0.0d0
      if (x1(i)/length_gf .lt. 5.0d5 .or. &
           (bounce .and. abs(i-ghosts1-ishock(1)) .le. 2)) then
         dK_turb_mask(i) = v_turb(i)**2
         v_turb(i) = 0.0d0
      else if (omega2_BV(i) .gt. 0.0d0 .and. rho(i) .le. rho_buoy_max*rho_gf) then
         v_turb(i) = max(v_turb(i), dts*omega2_BV(i)*Lambda_mix)
      endif

   enddo

end subroutine Brunt_Vaisala

! PNS only (pns_bv_average, docs/STIR_master_dev.tex item 5). Finds the PNS convective
! region, then averages the Ledoux term L = rho_grad - press_grad/cs2 in it over bv_nzones
! zones on each side, to remove its zone-to-zone noise around marginal stability. L is
! averaged as a whole, so that a neutral layer (L = 0) stays neutral. Active from
! bv_average_tpb after bounce. Output only: the local omega2_BV is kept in omega2_BV_local,
! the edges of the region in pns_conv_rin and pns_conv_rout (0: no region).
subroutine Brunt_Vaisala_PNS_averaging(rho_grad, press_grad, bv_pref)

   use GR1D_module, only: x1, x1i, omega2_BV, omega2_BV_local, cs2, &
     n1, ghosts1, ishock, bounce, time, t_bounce, bv_average_tpb, &
     bv_nzones, pns_conv_rin, pns_conv_rout
   implicit none

   real*8, intent(in) :: rho_grad(n1), press_grad(n1)   ! local gradients
   real*8, intent(in) :: bv_pref(n1)   ! omega2_BV = bv_pref * (rho_grad - press_grad/cs2)

   integer i, ifirst, ilast, iin, iout
   real*8 ledoux(n1)

   ifirst = ghosts1+1
   ilast  = n1-ghosts1

   omega2_BV_local(ifirst:ilast) = omega2_BV(ifirst:ilast)
   pns_conv_rin  = 0.0d0
   pns_conv_rout = 0.0d0

   if (.not. bounce) return
   if (time .lt. t_bounce+bv_average_tpb) return

   ! stay behind the shock
   if (ishock(1).gt.2) ilast = min(ilast, ishock(1)+ghosts1-3)

   call find_PNS_convective_region(iin, iout)
   if (iin .eq. 0) return
   pns_conv_rin  = x1(iin)
   pns_conv_rout = x1(iout)

   ! the averaging window is cut at the edges of the region, so that the
   ! strongly stable layers around it do not enter
   ledoux(:) = 0.0d0
   ledoux(iin:iout) = rho_grad(iin:iout) - press_grad(iin:iout)/cs2(iin:iout)
   do i=iin,iout
      omega2_BV(i) = bv_pref(i) * zone_average(ledoux, i, iin, iout)
   enddo

contains

   ! Average of f over bv_nzones zones on each side of zone i, with triangular weights
   ! n+1-|j-i| times the zone width. Fewer zones next to ia and ib, to stay centred.
   real*8 function zone_average(f, i, ia, ib)
      real*8, intent(in) :: f(n1)
      integer, intent(in) :: i, ia, ib
      integer :: j, n
      real*8 :: wj, wsum
      n = min(bv_nzones, i-ia, ib-i)
      zone_average = 0.0d0
      wsum = 0.0d0
      do j=i-n,i+n
         wj = dble(n+1-abs(j-i)) * (x1i(j+1) - x1i(j))
         zone_average = zone_average + wj*f(j)
         wsum = wsum + wj
      enddo
      zone_average = zone_average/wsum
   end function zone_average

   ! The convective layer is close to neutral: there the zone-averaged omega2_BV, in units
   ! of g/H_P, is ~1e-3 or less in size, and it drops below -1e-2 just outside. The region
   ! (zones ia to ib) is the largest group of contiguous zones with a value above
   ! -bv_eps_neutral and rho > rho_pns_min. The group needs at least 3 zones, at least one
   ! of them with omega2_BV > 0, and it must reach beyond 5 km, where v_turb is allowed.
   ! ia = ib = 0 if there is none. Uses the current time step only.
   subroutine find_PNS_convective_region(ia, ib)
      use GR1D_module, only: GR, alp, dphidr, press, rho, rho_gf, length_gf, &
        rho_pns_min, bv_eps_neutral
      integer, intent(out) :: ia, ib
      integer :: i, istart
      logical :: neutral
      real*8 :: omega2_scale
      ia = 0
      ib = 0
      istart = 0   ! first zone of the current group, 0: not in a group
      do i=ifirst,ilast+1
         neutral = .false.
         if (i .le. ilast) then
            if (rho(i) .gt. rho_pns_min*rho_gf) then
               omega2_scale = dphidr(i)**2*rho(i)/press(i)   ! g/H_P
               if (GR) omega2_scale = omega2_scale*alp(i)**2
               neutral = zone_average(omega2_BV, i, ifirst, ilast) .gt. -bv_eps_neutral*omega2_scale
            endif
         endif
         if (neutral) then
            if (istart .eq. 0) istart = i
         else if (istart .gt. 0) then
            ! the group istart to i-1 is complete: keep it if it is the largest so far
            if (i-istart .ge. 3 .and. i-istart .gt. ib-ia+1 .and. &
                 x1(i-1)/length_gf .gt. 5.0d5 .and. any(omega2_BV(istart:i-1) .gt. 0.0d0)) then
               ia = istart
               ib = i-1
            endif
            istart = 0
         endif
      enddo
   end subroutine find_PNS_convective_region

end subroutine Brunt_Vaisala_PNS_averaging
