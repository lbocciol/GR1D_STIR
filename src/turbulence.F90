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

   ! docs/Summary_of_changes.tex, Sec. 2. Buoyancy is free (not paid by the gas),
   ! dissipation goes to the gas, production is paid by the gas.
   use GR1D_module, only: x1, GR, v_turb, omega2_BV, v1, v, &
     alpha_turb, dphidr, press, rho, n1, ghosts1, turb_source, &
     alp, X, shear, diss, buoy, sqrt_gamma, ishock, c_turb, turb_production, &
     length_gf, turb_rate, lambda_cap_r, rho_buoy_max, rho_gf, &
     pns_paid, pns_paid_power, volume, energy_gf, time_gf, stable_buoy_ozmidov, pns_penetration_fp
   use Grad_module
   use turbulence_pns, only: paid_active, pns_paid_iout
   implicit none

   integer i, ib
   logical pen
   real*8 Lambda_mix, Lambda_diss, w_prod, w_bd, geo, r_pen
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
   pns_paid_power = 0.0d0
   ! E4 (pns_penetration_fp, docs/Summary_of_changes.tex): penetration zone x1(ib) < r <= x1(ib) + f_p Lambda(ib)
   ! above the PNS region of this step (ib its outermost zone, 0: none)
   ib = 0
   r_pen = 0.0d0
   if (pns_penetration_fp .gt. 0.0d0) ib = pns_paid_iout
   if (ib .gt. 0) then
      Lambda_mix = alpha_turb * press(ib)/(rho(ib)*dphidr(ib))
      if (lambda_cap_r) Lambda_mix = min(Lambda_mix, x1(ib))
      r_pen = x1(ib) + pns_penetration_fp*Lambda_mix
   endif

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
      ! E4: in the penetration zone a stable zone behaves like the convective layer (no Ozmidov limit,
      ! no buoyancy sink below)
      pen = .false.
      if (ib .gt. 0) pen = x1(i) .gt. x1(ib) .and. x1(i) .le. r_pen .and. omega2_BV(i) .lt. 0.0d0
      if (pen) Lambda_diss = Lambda_mix
      diss(i) = v_turb(i)**3 / Lambda_diss
      turb_rate(i) = v_turb(i) / Lambda_diss
      buoy(i) = v_turb(i) * omega2_BV(i) * Lambda_mix
      ! E3 (stable_buoy_ozmidov, docs/Summary_of_changes.tex): in stable zones the buoyancy sink uses the
      ! Ozmidov-limited length of the dissipation, v_t omega^2 min(Lambda, v_t/N) = -v_t^2 N
      if (stable_buoy_ozmidov .and. omega2_BV(i) .lt. 0.0d0) &
           buoy(i) = v_turb(i) * omega2_BV(i) * Lambda_diss
      if (pen) buoy(i) = 0.0d0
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
      ! pns_paid (step 2): in the PNS region the gas pays for the (unchanged) buoyancy production
      if (pns_paid) then
         if (paid_active(i)) then
            turb_source(i,3) = turb_source(i,3) - w_bd*rho(i)*buoy(i)
            pns_paid_power = pns_paid_power + w_bd*rho(i)*buoy(i)*volume(i)*time_gf/energy_gf   ! erg/s
         endif
      endif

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
     rho_gf, bounce, dK_turb_mask, &
     bv_abs_geff, lambda_cap_r, rho_buoy_max, omega2_BV_local, pns_paid, pns_paid_total
   use Grad_module
   use turbulence_pns, only: pns_paid_region, paid_active, omega2_total_eP
   implicit none
   
   !local
   integer i 
   real*8 dts
   real*8 Lambda_mix, H_P, h
   real*8 rho_grad(n1), press_grad(n1), v_grad(n1)
   real*8 bv_pref(n1)   ! omega2_BV = bv_pref * (rho_grad - press_grad/cs2)
   real*8 omega2_tot(n1)   ! pns_paid_total: omega2 of matter + w trapped neutrinos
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

   ! PNS steps 1-2 (pns_paid): the PNS region of this step, where the gas pays for the buoyancy.
   ! Step 3 (pns_paid_total): the region is found on the omega2 of matter + w trapped neutrinos
   ! (e + w E_nu, P + w P_nu, w = 1 - <a_asym>), and inside it omega2 is that term; outside it
   ! stays the matter one (docs/Summary_of_changes.tex, PNS step 3)
   if (pns_paid) then
      if (pns_paid_total) then
         omega2_BV_local = omega2_BV
         omega2_tot = omega2_BV
         call omega2_total_eP(bv_pref, omega2_tot)
         call pns_paid_region(omega2_tot)
         do i=ghosts1+1,n1-ghosts1
            if (paid_active(i)) omega2_BV(i) = omega2_tot(i)
         enddo
      else
         call pns_paid_region(omega2_BV)
      endif
   endif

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
