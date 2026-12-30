# Kompaneets approximation for inelastic neutrino-nucleon scattering in GR1D

**Status (2026-12-27): steps 0-5 of Part 5 done, all A, P, C and G tests pass (gfortran, ifort, debug builds; dumps in collapse, at bounce, 4 and 44 ms after it), full runs S0-S4 done with 12 and 18 groups. The code follows this plan except for the safeguard of Part 3 step 4, see "Changes made during implementation". Results in "Results and checks".** Update this line as steps are finished. Baseline for all "unmodified code" comparisons: commit 4c1018d, the last one before the Kompaneets code (03497af plus nine fixes, see the last section; `m1-opt` has the same fixes and the same `src/`).

Cluster setup used: `make.inc` with ifort and HDF5 1.14.0-impi; tables `../Tables/EOS/SFHo_low.h5` and `../Tables/NuLib/NuLib_SFHo_noweakrates_new_ng12.h5`, profile `~/profiles/Farmer2016/mesa20.short`; reference binary `RunDir/GR1D_ref_4c1018d`; Slurm partition ComputeNew, 16 threads.

## Context

GR1D's M1 transport treats neutrino-nucleon scattering as elastic: NuLib's transport opacity `eas(:,:,:,3)` only damps the flux, so the recoil energy exchange with nucleons is missing. Wang & Burrows 2020 (PRD 102, 023017; `../Wang2020.pdf`) give a Kompaneets form of it that costs O(N groups), conserves neutrino number to machine precision and vanishes in equilibrium.

Goal: branch `Kompa` (from `m1-opt`), all physics in one new file `src/M1/M1_Kompaneets.F90`, a few hook lines elsewhere, tests in `tests/kompaneets/`.

Decisions by the user (2026-12-27):
- High density: paper rate by default, plus a switch for the rate suppressed like the NuLib table.
- Full runs to 100-200 ms postbounce happen on a cluster. The whole `Kompaneets/` folder moves there and work continues from this plan, so it is self-contained and paths are relative to the repository root (`../` holds tables, profile, papers).
- Tests live in the repository, with their own Makefile.

**Correction to what the high-density question said.** It claimed the paper's rate is too fast above ~1e12 g/cc relative to the elastic opacities. That is true for the scattering *rate* but mostly not for the *energy exchange*, which is what this term computes (sum rule). Exact degenerate structure function, Eq. (2), over the paper's Eq. (4):

| rho, T [MeV] | scattering rate | energy exchange | NuLib blocking factor |
|---|---|---|---|
| 1e13, 10 | 0.89 | 0.99 | 0.92 |
| 1e14, 20 | 0.70 | 0.94 | 0.70 |
| 3e14, 20 | 0.44 | 0.83 | 0.43 |

So the default is better justified than the question implied, and the switch over-suppresses at least the blocking part. It is kept, off by default, as a sensitivity test. The many-body part S_A was not tested against an interacting structure function.

## Part 1. Equations (fluid frame)

eps and T in MeV, m = 939 MeV, N = n, p. sigma0 = 2 G_F^2 (hbar c)^2/(3 pi) = 1.124e-44 cm^2/MeV^2.

- V_n = -1/2, V_p = 1/2 - 2 sin^2(thW), A^2 = (gA/2)^2; sin^2(thW) = 0.23129, gA = 1.2723. delta_N = (V^2-A^2)/(V^2+3A^2) (Eq. 18): -0.1057 (n), -0.3318 (p). V^2+5A^2: 2.2734 (n), 2.0248 (p).
- kappa_N = sigma0 (V^2+5A^2) n_N eps^2 (Eq. 17), n_N = rho X_N/amu.
- **df/dt = eps^-2 d/deps { Gamma [T df/deps + f - b f^2] }**, Gamma = c (eps^4/m) sum_N kappa_N R_N (Eqs. 41/42, 46/47).
- Correction: lambda_N = a_N eps/m - b_N T/m (Eq. 45), a = 8(2-delta)/(3-delta), b_N = (50-22 delta)/(3-delta). The paper's 1-lambda turns negative near 180 MeV (anti-diffusion; GR1D's top interface is at 225 MeV). **Default: R_N = (1+b_N T/m)/(1+a_N eps/(2m))^2**, equal to 1-lambda at first order and always positive. `icorr`: 0 none, 1 paper (floored at 0), 2 default. A module constant, not a run parameter.
- Anisotropy (Eqs. 30/46): b = 1 - aH h^2 - aK k^2, aH = 3(1-delta)/(3-delta), aK = 2 delta/(3-delta), h = |H|/J, k = (3 chi-1)/2; aH + aK = 1, so b = 0 for a beam. **Limit h_j to min(h_j, max(0, 1-f_j)), the largest flux Pauli blocking allows:** in nearly full groups b < 1 would otherwise move the zero-flux limit to 1/b > 1. Per edge use h_L h_R and k_L k_R, Gamma_N-weighted, clipped to [0,1].
- Matter heating (Eqs. 44/49): discrete form sum_edges F (eps_{j+1}-eps_j), identical to the energy lost by the J_j.
- **Not added:** dH/dt = -sigma_tr n c x^2 H (Eq. 37). `eas(:,:,:,3)` already contains it (equal to n_N sigma_tr within 0.5% at low energy and density).
- Suppression switch (`kompaneets_suppression = 1`; reproduces the table to 0.4% from 1e9 to 5e14 g/cc where nucleons are free): n_N -> n_N xi/sqrt(1+xi^2), xi = 3T/(2 E_F), E_F = (hbar c)^2/(2 m_u) (3 pi^2 n_N)^(2/3); and A^2 -> S_A A^2 in all couplings, S_A = 1/(1+A(1+B exp(-C))), n = n_b in fm^-3, A = 920 n (1-Ye+Ye^2)/T^1.22, B = 3.05/T^0.75, C = 6140 n Ye(1-Ye)/T^0.5 + 1.5e13 n^4/T^6.

Misprints in the paper: G^2 = 1.55e-33 is 2.4% low (use 1.588e-33 cm^3 MeV^-2 s^-1 in GR1D; Table II needs 1.55e-33 and n = rho/939 MeV); (14),(15) lack (1-mu); (17) hbar^3 is dimensionally wrong; (21) should be d(xI)/dx; (32),(37) lack c; K_nu in (25) is 3 P2; x^2 in (B2),(B4) belongs in the numerator.

## Part 2. Discretisation and solver

Weights w_j = eps_j^2 Delta_j (GR1D's J_j/eps_j count). Edge between L=j and R=j+1 at e = bin top: h = eps_R-eps_L, z = h/T, theta = (e-eps_L)/h, psi = ln[f/(1-f)].

- d = clip(psi_R-psi_L, -8, 5); anchor on the fuller side (psi_L' = psi_L if f_L >= f_R, else psi_R-d); psi_R' = psi_L'+d; psi_I = psi_L'+theta d.
- Ghat = Gamma(e) (T/h) B(d+z) f_I(1-f_I)/[f_R'(1-f_L')], B(Y) = Y/(1-exp(-Y)); frozen at the start of the step. Evaluate the f-factors in logs but keep Gamma outside (`ghat = Gam*exp(...)`): with icorr=1 the floored Gamma is 0 at 225 MeV and log(0) gives NaN.
- **F = Ghat [ f_R(1-b f_L) - e^-z f_L(1-b f_R) ]**; w_j df_j/dt = F_{j+1/2}-F_{j-1/2}; F = 0 at both ends.

This is the paper's flux with ln[f/(1-f)] interpolated linearly to the edge. It is exactly zero for any Fermi-Dirac spectrum at T, conserves number by construction and keeps 0 <= f <= 1. Do not replace it by a textbook form; heating error on the 12-group grid (checked twice with independent codes):

| T/T_nu [MeV] | central | Scharfetter-Gummel | log form (used) |
|---|---|---|---|
| 1/3.5 | +142% | -73% | +2.6% |
| 2/4.5 | +171% | -66% | +2.8% |
| 3/3.5 | +632% | -50% | +2.6% |

Time integration: out-rate times dt reaches 1e2-4e3 at rho >= 1e13 (3.7e3 at the centre of real dumps), so backward Euler with Newton. With g = dtau Ghat, e = e^-z, per edge:
u = g[1-b(1-e) f_L], a = g[e+b(1-e) f_R], q = g b(1-e) f_L f_R, and
(w_j+a_j+u_{j-1}) f_j - u_j f_{j+1} - a_{j-1} f_{j-1} = w_j f0_j + q_j - q_{j-1}.
0. Input guard: GR1D can hand over f slightly above 1 (comment at `M1_implicitstep.F90:570-573`; see Known limits) or as low as 1e-100. Limit f to [1e-90, 1-1e-12] only where logs are taken and for the first iterate; the right-hand side keeps the true w f0, so number is still exact.
1. Eliminate without subtraction: what_1 = w_1, p_j = what_j+a_j, what_{j+1} = w_{j+1}+u_j what_j/p_j, r_{j+1} += a_j r_j/p_j; back: f_j = (r_j+u_j f_{j+1})/p_j.
2. Clip iterates to [0, 1]; converge on max|df|/max(f,1e-90) < 1e-9, where df is the change between two *clipped* iterates (with unclipped ones every input with f > 1 fails); at most 30 iterations.
3. Finish with one frozen sweep (u = g(1-b f_L), a = g e(1-b f_R), q = 0): only positive arithmetic, number exact to round-off.
4. Not converged, or any f > max(1, max f0)(1+1e-9) after the final sweep (not tighter than the tolerance of step 2, or round-off counts as a failure): if b < 1 on any edge, redo the step with b = 1 (the paper's isotropic form). If that also fails, halve dtau, still with b = 1, up to 2^6 sub-steps. Still failing: leave the group set unchanged and print a rate-limited warning.

Prototypes (three independent codes): no failures in 20000 random states over T 0.1-50, rho 1e9-1e15, f 1e-90 to 1; 3-5 iterations on average; number to 8e-16. First failures at stiffness dt*Ghat/w ~ 1e6; GR1D reaches ~1e5. With the limit on h, the b = 1 redo and f up to 1.05 (one more code, 1e6 random states): no failed solve, number to 1e-15; b = 1 was needed in 1-17% of these deliberately extreme states, sub-steps in fewer than 1 of 1e5. On 15 post-bounce dumps of 18-group runs: no redo, no sub-step, f never above max(1, input).

## Part 3. Coupling to GR1D (fluid to lab)

Placement: after `M1_implicitstep`, before `M1_conservativeupdate` (`Step.F90:456-460`). Same T and Ye as `eas`, one matter update, `M1_implicitstep.F90` untouched. In a toy steady state against a fully coupled solve the group errors were 0.06-1% (1e10 to 1e13 g/cc), better than placing it before the transport except at 1e13 (0.19% against 0.13%).

No stage of the step is in the fluid frame: E and F are lab-frame throughout, fluid moments are computed from them and never written back, and only sources are converted. `M1_explicitterms` is no exception, so putting the term there would not help consistency (toy model):

| Placement | Stability | Other |
|---|---|---|
| explicit rate in `M1_explicitterms` | unstable from about 1e12 g/cc | |
| own implicit solve there, passed on through `D_M1` | up to a Courant number of 0.5, which is phase 3's `cffac` | biased steady state; can make E negative and trigger the repairs in `M1_implicitstep`, which break number conservation |
| **own implicit solve after the transport (used)** | up to 0.95, the largest tested | smallest error |

Group energies are fluid-frame; E, F are lab-frame. Per zone k and species i (W, v, X, alp chosen as in `M1_implicitstep.F90:212-260`, including non-GR and `v_order=0`; g_i = 4 for nux, 1 otherwise):
1. J = `q_M1_fluid(k,i,:,1)`, f = J*`M1_moment_to_distro`/g_i, h = X |`q_M1_fluid(k,i,:,2)`|/(W J), chi = `q_M1_extra(k,i,:,4)`.
2. dtau = alp dts/W. The kernel returns Gamma/c in MeV^3 cm^-1, so dtau*Gamma = (Gamma/c) * `nulib_opacity_gf` * dtau. After `M1_init`, `nulibtable_energies/etop/ebottom` are in code units (divide by `nulib_energy_gf`); `nulibtable_ewidths` is still in MeV. Solve for f*. J* = g_i f* `M1_moment_to_distro_inverse`, dJ = J*-J.
3. The fluid-frame source is isotropic, S^a = s u^a (as GR1D's emissivity: `alp*W*eta`, `alp*X*W*v*eta`), hence **dE = W^2 dJ, dF = X W^2 v dJ**. W and v are `W_M1`, `v_M1`, dts is dts/`gam_M1` (without rotation W, v and 1), see "Rotation".
4. Safeguard, with Fh = F/X, d = 1e-8 and E - v Fh = J + v H > 0:
   - First, per zone and species, dJ -> theta dJ in all groups, theta = min(1, min_j (1-1e-6)(E - v Fh)_j/(-dJ_j)) over the groups with dJ_j < 0. This keeps sum(dJ/eps) = 0.
   - Then, in a group with dJ < 0 and (E+dE <= 0 or |Fh+dFh| > E+dE): N = E - v Fh + dJ, s = sign(Fh+dFh), E' = N/(1 - v s (1-d)), Fh' = s (1-d) E'; use dE = E'-E, dF = X (Fh'-Fh).
   - Number is exact, because W(E - v Fh)/eps is the lab-frame number density and changes by W dJ/eps. Do not scale E and F by J*/J instead: that loses number, by a fraction v h of the change.
5. Matter, with the dE and dF actually used (after step 4): `M1_matter_source(k,2) -= sum(dF)/(X*dts)`, `M1_matter_source(k,3) -= sum(dE)/dts`, `(k,4)` unchanged (no lepton exchange).
6. Keep consistent: recompute `q_M1_fluid(1:2)` with the formula of `M1_implicitstep.F90:1440-1447`; `energy_nu += 4pi sum(dE)`, `mom_nu += 4pi sum(dF)`, `press_nu += 4pi sum(q_M1(3) dE)/X^4` (same powers as `M1_implicitstep.F90:1496-1498`, whatever they are at the time, see Known limits; read by `con2GR` and `GR_alp` right after). `ynu` and restart files need nothing.
7. The recomputed J differs from J* by (p-v^2) v^2 W^4 dJ, p = q_M1(3)/X^2, because the Eddington factor is frozen: at most 0.1% of dJ at v = 0.03, 1% at 0.1, 10% at 0.3. Accepted. Check number conservation on J*, and take the heating from dJ, never from a flux recomputed from the final f.
8. Count the events: theta < 1, safeguarded groups, solves redone with b = 1, sub-stepped and failed solves, and keep the largest input f. Print them at most every 100 steps, like the other M1 warnings.

X_n, X_p come from one `nuc_eos_full` call per zone (keytemp=1, outputs 10 and 11, as in `M1_updateeas.F90:118`), because `massfrac_n/p` lag the hydro step and are zero right after a restart.

## Part 4. Files

`src/M1/M1_Kompaneets.F90`: module `kompaneets_kernels` (no GR1D dependencies) plus the driver, which sits under `#ifndef KOMPANEETS_STANDALONE` so the kernels compile alone.

```fortran
module kompaneets_kernels
  kom_nucleons(rho, T, ye, xn, xp, isupp, nn, np, SA)
  kom_couplings(iN, SA, c1, dN, a, b, aH, aK)               ! c1 = V^2+5 S_A A^2
  kom_grid(ng, ebot, etop, ecen, w, h, eint, theta)
  kom_gamma(ng, eint, T, nn, np, SA, sigma0, icorr, Gam, wn) ! Gamma/c; wn = neutron share
  kom_blocking(ng, f, hflux, chi, SA, wn, bedge)             ! limits hflux to 1-f
  kom_edge_rates(ng, h, theta, f, T, Gam, ghat, ez)
  kom_flux(ng, f, ghat, ez, bedge, Flx)                      ! tests and diagnostics
  kom_tridiag(n, w, a, u, rhs, x)
  kom_implicit(ng, w, h, theta, f0, T, Gam, bedge, dtau, f, niter, ierr)
  kom_fluid_to_lab(ng, eps, E, F, J, dJ, W, v, X, dE, dF, nguard, ok)
end module
subroutine M1_Kompaneets(dts)   ! OpenMP over zones, species loop inside
```

Changes to existing files:
- `src/GR1D_module.F90` (~205): `logical :: do_kompaneets = .false.` and `integer :: kompaneets_suppression = 0`
- `src/input_parser.F90` (after line 196): two optional parameters through `parameter_exists`, as `alp_stop` is read, so old parameter files keep working
- `src/Step.F90` (between lines 456 and 458): `if (do_kompaneets) call M1_Kompaneets(dts)`
- `src/Makefile` (after line 48, `M1/M1_updateeas.F90 \`): `M1/M1_Kompaneets.F90 \`

The driver stops if `do_kompaneets` is set without the nuclear EOS or with an M1 test case.

## Part 5. Implementation steps

| Step | Where | What | Must pass before the next step |
|---|---|---|---|
| 0 (done) | local machine | `git switch -c Kompa`; copy this plan to `tests/kompaneets/PLAN.md` so it moves with the folder. Not committed unless asked. | - |
| 1 | cluster | `kom_nucleons`, `kom_couplings`, `kom_grid`, `kom_gamma`, `kom_blocking` | P12-P15, A12, A13 |
| 2 | cluster | `kom_edge_rates`, `kom_flux` | P1 (flux), P6, A1-A11 |
| 3 | cluster | `kom_tridiag`, `kom_implicit` | P1-P5, P7-P11, both builds |
| 4 | cluster | `kom_fluid_to_lab` | C1-C3, both builds |
| 5 | cluster | driver and the four hook edits | C4-C9, then G1-G6 in order |
| 6 | cluster | full runs | S0-S4 |

Cluster setup before step 1: `make.inc` from `make.inc.template` (it is git-ignored) with `HAVE_NUC_EOS=1`, `HAVE_LAPACK=1`, `HAVE_OMP=1`, `HAVE_HDF5_OUTPUT=1`; build and keep one binary of the baseline commit (see the status line) as the reference for G1 and G2.

Files in `tests/kompaneets/`: `Makefile` (targets `unit hook debug python gr1d`, compiler from the command line), `README.md`, `.gitignore`, `test_utils.F90`, `test_couplings.F90`, `test_flux.F90`, `test_implicit.F90`, `test_lab_mapping.F90`, `test_hook.F90`, `stub_nuc_eos.F90`, `ref_kompaneets.py` (exact integral and scheme port, numpy only; writes `reference/heating.dat`), `check_table.py` and `check_onestep.py` (h5py), `run_gr1d_short.sh`, `compare_runs.py`, `params/`. Each Fortran test is its own program ending in `stop 1` on failure, so `make -j unit` runs them at the same time, in seconds.

## Part 6. Tests

### Paper tests (A)

Setup of Section III: G^2 = 1.55e-33 (sigma0 = 1.0972e-44), n = rho/939 MeV, rho = 1e10, Ye = 0.2, free nucleons, b = 1, f = D/(exp(eps/T_nu)+1), D = 1-sqrt(1-0.4^2) = 0.083485, one species.

Exact integral of Eq. (8) with Eq. (4): 96 Gauss-Legendre nodes in eps on [0, 45 T_nu]; 16 in y = sqrt(1-mu) on [0, sqrt2], dmu = 2y dy; 64 in omega on [-(8 sig+w0), min(8 sig+w0, eps)] with q0 = eps sqrt2 y, w0 = q0^2/2m, sig = q0 sqrt(T/m). Converged to 4e-6 in milliseconds. Heating = sum of omega f(1-f') over all scatterings.

Heating error in % against the exact integral, icorr = 0 / 1 / 2 (fine: 4000 uniform bins to 45 T_nu; log12: 2-120 MeV with geometric centres):

| T, T_nu | exact Q/rho [erg/g/s] | fine | log12 | GR1D 12 groups | paper Table I |
|---|---|---|---|---|---|
| 1, 3.5 | 1.1985e18 | 12.69/-1.36/0.13 | 13.08/-1.03/0.47 | 15.47/1.06/2.59 | 13.1, -1.0, -0.7 |
| 1, 4.5 | 7.2984e18 | 16.94/-2.42/0.16 | 17.35/-2.09/0.50 | 19.83/-0.02/2.63 | 17.3, -2.1, -1.8 |
| 1, 5.5 | 3.0160e19 | 21.24/-3.79/0.19 | 21.61/-3.48/0.50 | 24.26/-1.41/2.68 | 21.6, -3.4, -3.3 |
| 2, 3.5 | 7.3580e17 | 10.80/-0.98/0.23 | 11.20/-0.63/0.58 | 13.50/1.42/2.66 | 10.9, -0.8, -0.5 |
| 2, 4.5 | 5.3168e18 | 15.04/-1.90/0.31 | 15.45/-1.56/0.65 | 17.87/0.50/2.76 | 15.2, -1.8, -1.5 |
| 2, 5.5 | 2.3887e19 | 19.33/-3.13/0.38 | 19.70/-2.81/0.70 | 22.29/-0.74/2.86 | 19.5, -3.0, -2.8 |
| 3, 3.5 | 2.5742e17 | 8.74/-0.64/0.28 | 9.18/-0.25/0.67 | 11.25/1.62/2.56 | 8.8, -0.6, -0.2 |
| 3, 4.5 | 3.2698e18 | 13.11/-1.43/0.40 | 13.52/-1.08/0.76 | 15.85/0.94/2.82 | 13.2, -1.4, -1.0 |
| 3, 5.5 | 1.7413e19 | 17.40/-2.52/0.52 | 17.78/-2.20/0.84 | 20.30/-0.14/2.98 | 17.5, -2.4, -2.3 |

| ID | Test | Tolerance |
|---|---|---|
| A1, A2 | Table I without/with lambda: fine grid, icorr 0/1, against the paper | 0.6 points |
| A3 | Table I coarse bins: log12, icorr 1, against the paper | 0.5 points |
| A4 | the table above, all cases (regression) | 0.05 points |
| A5 | GR1D grid, default icorr 2, against exact | 4% |
| A6 | Table II, Q per gram | 1% |
| A7 | Fig. 1: Eq. (2) against Eq. (4), T=3, mu=+-0.5 (Python) | 1% of peak |
| A8 | Fig. 2: I_nu on 60 bins for (1,5.5), (3,3.5), max error/max I | 1.3 x (0.058, 0.007) icorr 1; 1.3 x (0.040, 0.005) icorr 2 |
| A9 | Fig. 3: edge flux / number per bin on 12 bins | log12 icorr 1: 1.3 x (0.06/0.06, 0.007/0.007); GR1D icorr 2: 1.3 x (0.045/0.082, 0.011/0.017) |
| A10 | Fig. 4: f = 0.5 exp(-(eps-eps0)^2/2/5^2), eps0 = 10, 20, fine grid (paper gives no T; T = 1 inferred) | 2% icorr 1; 4% icorr 2 |
| A11 | same on 12 bins, regression only (5 MeV width is unresolved): log12 icorr 1 -12.2, -21.7%; GR1D icorr 1 -15.7, -21.4% | 0.1 points |
| A12 | order of the correction: m x 1, 4, 16; residual ratio per factor 4 (Python) | icorr 0: 3.8-4.3; 1: 14-18; 2: 12-17 |
| A13 | anisotropy: f f' -> f f'(1+3h^2 mu+5k^2 P2(mu)), m x 256, against b (Python) | 1e-4 |

### Property tests (P), GR1D grid; random states over rho 1e9-1e15, T 0.5-60 MeV, dt 1e-8 to 5e-6 s

| ID | Assertion | Tolerance |
|---|---|---|
| P1 | Fermi-Dirac at T, eta in +-50: zero flux; one stiff step leaves E unchanged | 4 machine eps; 1e-11 |
| P2, P3 | number conserved; dE = -sum F h with F from cumulative sums | 1e-14; 1e-12 |
| P4 | 0 < f <= max(1, input); no failed solve once the b = 1 redo and the sub-steps are allowed; on average at most 6 iterations | 1e-9; exact; - |
| P5 | 200 growing steps relax to FD(T, same number); free energy never rises | 1e-9; 1e-13 |
| P6 | b = 0: linear, zero flux for exp(-eps/T), non-zero for FD with eta = 3 | - |
| P7, P8 | stiffness 1e-3 to 1e5 converges; at 1e9 either a valid f or f unchanged plus an error code | - |
| P9 | groups at 1e-90 (top, bottom, single full, alternating) one group at f = 1+6e-4, 1.01 and 1.05, and nearly full groups out of equilibrium with b < 1: no FPE, f > 0, f <= max(1, input) to 1e-9, number | 1e-13 |
| P10 | first-order in time (T=3, T_nu=5.5, rho=1e13, 1-256 sub-steps) | 0.9-1.05 |
| P11 | matter heats if and only if T_nu > T (abs(T_nu/T-1) > 0.15) | - |
| P12 | R_N: icorr 2 positive to 340 MeV, icorr 1 zero at 173 (n)/168 (p) MeV for T->0, no NaN when floored | - |
| P13, P14 | b = 1 isotropic, 0 for a beam; couplings of Part 1 | 1e-12; 1e-4 |
| P15 | rate against the table at 5.5 MeV where X_n+X_p > 0.99 (h5py): suppression 1 gives table/kernel 0.999 (nue), 0.981 (nux) | 0.005 |

### Coupling tests (C: kernels and a stub-EOS driver; G: GR1D itself)

| ID | Assertion |
|---|---|
| C1 | v = 0: dE = dJ, dF = 0 exactly |
| C2 | random E, F, v to 0.5: W(dE - v dF/X) = W dJ to 1e-14 |
| C3 | after the safeguard E > 0, abs(F)/X <= E and W(dE - v dF/X) = W dJ to 1e-13 always, including states with theta < 1; unguarded J mismatch equals the formula of Part 3 step 7 |
| C4 | `energy_nu`, `mom_nu`, `press_nu` equal a fresh sum over `q_M1`, to 1e-13 (X = 1.3, so a wrong power of X shows) |
| C5 | `M1_matter_source(k,3)*dts = -sum dE`, `(k,2)*dts = -sum dF/X`, `(k,4)` unchanged |
| C6, C7 | grid units consistent with `M1_moment_to_distro`; nux with g = 4 equals nue at J/4 |
| C8, C9 | 1, 2, 8 threads bit-identical; ghosts, zones beyond `M1_imaxradii` and unevolved species untouched |
| C10 | same gas and neutrinos in the fluid frame at v = 0 and +-0.3, different `alp` and `X`: same exchange in the same proper time |
| C11 | driver with vphi = 0.7, with and without radial velocity to 0.3: dJ = dE - v dF/X as at rest after the same proper time, where the safeguard did not act |
| C12 | same runs: number conserved in every zone, energy given to the gas is what J lost, `do_rotation` without rotation changes nothing |
| G1 | unmodified code, 1 against 8 threads: bit-identical, otherwise its noise is the tolerance below (3 against 4 threads was bit-identical over 300 steps, 2026-12-27) |
| G2 | unmodified binary against `Kompa` with the flag absent and with 0, 20 steps in each phase: `h5diff` empty |
| G3 | one step on and off from the same dump: per zone and species sum((dE - v dF/X)/eps) = 0 to 1e-10, dF = X v dE to 1e-6 where the safeguard did not act, matter gains -4 pi sum dE |
| G4, G5 | flag on: thread count as G1; two restarts from one dump bit-identical |
| G6 | flag on and off for 3 ms from a dump just before bounce: the largest nue f with the flag on exceeds the flag-off value by less than 1e-4 |

G tests restart from a dump and set `ntmax` to N0+1 or N0+20; the code writes a restart file on exit, which is compared. Unit and hook tests run twice: `-O2`, and `-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -finit-real=snan`. Full GR1D in debug: G3 only, `make DEBUG=1 HAVE_OMP=0`, no FPE traps.

## Part 7. Full runs on the cluster

Differences from `sample_parameter_files/latest_recommended_params` (run from the repository root):

| Parameter | Value |
|---|---|
| `outdir` | `RunDir/off` etc. (git-ignored). Must exist; wiped at start |
| `profile_name` | `../mesa20.short` (its mass column is all zero, so the envelope binding energy output is meaningless) |
| `eos_table_name`, `limit_EoS_table` | `../SFHo_low.h5`, 1 (the second is missing in the sample) |
| `opacity_table`, `number_groups`, `include_epannihil_kernels` | `../NuLib_SFHo_noweakrates_new_ng12.h5`, 12, 0 |
| `tend_wallclock` | below the queue limit. **Put it after `tend`**: the parser matches name prefixes |
| `tend` | t_bounce + 0.02, 0.1, 0.2 |
| `do_kompaneets`, `kompaneets_suppression` | per run |

Runs: R1 off; R2 on; R3 on with suppression; R4 on and off for 20 ms from a 50 ms dump with the phase 3 CFL halved (separates time-step error from physics); R5 on with 18 groups: `../Tables/NuLib/NuLib_SFHo_rho82_temp85_ye51_ng18_ns3_Itemp85_Ieta81_version1.0_20210217.h5` on the cluster, on and off.

Stages: S0 200 steps from the start with the flag on, also measures the cost; S1 flag off through bounce with dumps every 5 ms; S2 R1-R3 all from the same last pre-bounce dump to +20 ms; S3 to +100 ms; S4 to +200 ms. Rough cost estimate, to be replaced by S0: 4.6e5 steps, a few hours per run.

Expected, on minus off, at 50-200 ms (sizes are estimates, not targets):
- nux mean energy lower, the clearest signal; its number luminosity changes much less.
- Matter at about 1e11-1e13 g/cc warmer; anue, then nue, luminosity and energy slightly higher.
- Net gain-region heating up by a few to 10%; shock radius slightly larger.
- Bounce time, central density and central Ye almost unchanged. R3 close to R2.

Mueller, Janka & Marek 2012 (arXiv:1202.0815) report the first two trends, but for a whole improved rate set and partly read here through a summary; check it before quoting numbers.

A run has failed if it stops early, prints NaN, "no tolerance after 100 iterations" or more than a few Kompaneets warnings, shows "ye seems unstable" lines absent in R1, raises the nux mean energy, lets `totalmass` drift away from R1 by more than 1e-4 (checks Part 3 step 6), or if R4 changes the nux mean energy by more than 20% of the on-off difference.

## Known limits

- **Meaning of J_j (largest).** The scheme takes J_j as the value at the bin centre, as GR1D's emissivity does. If transport makes it closer to a bin average, heating is overestimated by 20-60% on 12 groups and 5-17% on 18. Repeat one run with an 18-group table if available.
- **nue f slightly above 1 around bounce.** In all full 18-group runs checked, the central nue f is above 1 for about 2.5 ms around bounce, by 3e-4 to 6e-4 at most. The frame conversion is not the cause: the lab-frame value is above 1 too, at |v| < 1e-4. Likely cause, not proven: advection (upwinded interface velocities) and energy-group coupling (centred dv/dr and v/r) use different discrete divergences, 13-18% apart in the innermost zone shortly before bounce; the size of the excess was not reproduced. Kompaneets handles such input and conserves number, but does not remove an excess that transport keeps feeding.
- Two existing issues, left unchanged by the user's decision (2026-12-27): `press_nu` (`M1_implicitstep.F90:1496`) is P_rr/X^4, while `GR_alp` needs P_rr/X^2 (X^2 up to about 1.18); and the `M1_nux_*spectra*` output holds 4f, so it reads up to 2 where f is 0.5.
- Weak magnetism is absent (about +-17% at 54 MeV for nu/anti-nu, largely cancelling for nux) but present in NuLib's elastic opacity.
- Matter T is held fixed during the solve, as for absorption.
- `M1_heat_fac` /= 1 also scales this heating in the gain region.
- One 5e-7 s step from a spectrum far from equilibrium has a heating error of -0.5% at 1e11, -3% at 1e12 and -13% at 1e13 g/cc (backward Euler). R4 checks that this does not matter in practice.

## Changes made during implementation (2026-12-27)

- **Safeguard of Part 3 step 4: local instead of one factor theta for all groups.** theta was implemented first. In real runs a nearly empty top group then scaled down the exchange of the whole zone (up to 5 zones and species per step around bounce, up to 26% in C10), and the 12-group run stopped at bounce in `M1_implicitstep` ("no tolerance after 100 iterations"), because groups were left almost empty in the lab frame or as an extreme beam. Now: a group with dJ < 0 and (E+dE <= 0 or |Fh+dFh| > E+dE) gets dE = E dJ/J, dF = F dJ/J, which keeps E > 0 and |Fh| <= E. The number this gets wrong, a part v H/J of dJ, goes to the next group below that takes it (then above), so sum((dE - v dFh)/eps) = 0 stays exact.
- **Groups are not emptied below 1e-18 of the largest one** (`kom_empty`, less than rounding for number and energy). Without it the first 18-group run stopped 0.6 ms after bounce: the energy flux of `M1_explicitterms` took more out of the top group (1e-51 next to 1e-41 below it) than it held, and the repair in `M1_implicitstep` does not cure that.
- C10 added: the same gas and neutrinos in the fluid frame at v = 0 and +-0.3, with different `alp` and `X`, exchange the same energy in the same proper time, to 7e-16.
- G6 measured with an instrumented copy: largest nue f - 1 with the flag off / on 2.90e-3 / 2.47e-3 (12 groups), 1.429e-2 / 1.435e-2 (18 groups).
- P5 needs up to 20000 steps at a stiffness of 1e5 (the lowest edges couple weakly) and T >= 3 MeV. P10: order 0.94 on average over 1-256 sub-steps, 1.00 at the smallest; 0.80 between 1 and 2. P15: 0.998 (nue), 0.981 (nux), 0.963 (anue, weak magnetism).
- G3 matter energy: only testable where the exchange exceeds the noise of the EOS root find (about 1e-9 of rho eps), so not in early collapse.
- Fixed: `Calculate_additional_derivs` (`nuc_eos/readtable.F90`), EOS derivatives for the convection criterion. No `implicit none`, undefined `hbarc_mevcm` (all of `ynu` was Inf) and single-precision `fnu`, `fanu`; derivatives at the lowest Ye stored at `(i,1,k)` instead of `(i,j,1)`; pressure of the wrong point at the Ye ends of `dpdye`; log10 P instead of P in `dpdrho`; missing ln(10) in `dpdye`, `dsdye`, `dyLdT`, `dyLdrho`; NaN in the constant-Y_L tables where `dpdye` = 0. All tables checked at every point against derivatives computed independently from the EOS file, the combined ones against P along constant s and Y_L. No effect on the evolution: nothing here calls the routines that use them, runs stay bit-identical to the baseline.
- Never copy a new binary over one that is running (a run died of SIGTRAP).

## Production runs (2026-12-28 to 30)

Term off and on, no NaN and no solver failure in any of them.

- **The term makes stars explode earlier.** Shock at 400 km after bounce: mesa20, alpha_turb 1.55, 335 ms off and 288 ms on; LC18 `015a000`, 1.55, 478 and 316 ms. mesa20
  with the term on: 313 ms with alpha_turb 1.50, 359 ms with 1.45, not within 500 ms with 1.40. About 1.48 reproduces the 335 ms. **alpha_turb needs a new calibration,**
  with more than one star, because `015a000` reacts much more strongly.
- **Collapse to a black hole hardly changes.** 045.0 (rotating) from the progenitor: 1.6 ms earlier with `M1_rotation_level` 1, 0.7 ms later with level 2, of about 350 ms.
  The mean energy of nux is 6% lower, luminosities change by about 1%. `040a300` (no rotation), restarted from a dump: nux mean energy 6% and luminosity 2% lower.
- More messages "transferring terms to implicit" than before come from energy groups that are almost empty. No effect on the results.

## Rotation (2026-12-28)

With `do_rotation` the W of the hydro contains vphi, 1/W^2 = 1 - v^2 - 2/3 vphi^2 (`con2prim.F90`), while v is the radial velocity alone. M1 used both together in all its terms, but its formulas need W^2 (1-v^2) = 1. With a = W^2 (1-v^2) > 1, compared with exact Lorentz boosts: emission and absorption changed J too fast by a^2 and heated the gas too much by a, the drag on the flux was too large by a^2. The first version of this term had the same errors. a at 1e11 to 1e13 g/cc: 1.01-1.07 in the earliest and up to 1.20 in the latest AD22 dumps, 1.37-1.39 in 16TI.

Now (`src/M1/M1_frame.F90`) E and F are the moments seen by an observer who moves with vphi but not with v:

- W_M1 = sqrt(1+W^2 v^2), v_M1 = W v/W_M1, gam_M1 = W/W_M1. W_M1^2 (1-v_M1^2) = 1, so all formulas of M1 and of this term hold unchanged.
- The clock of this observer is slow by gam: every zone advances by dt/gam, in the spatial flux, the energy coupling, the interactions and this term. Conserved per coordinate volume are gam E and gam F: when gam changes, `M1_frame` keeps these products.
- The gas gets leptons and radial momentum as before and the energy divided by gam. At fixed angular momentum that is the exact heat in its own frame.
- `energy_nu`, `mom_nu`, `press_nu` for the metric stay the plain sums of E, F and P. The lab energy would also contain the rotational energy of the neutrinos, gam^2 (1-1/gam^2) (E+P_phi), but the gas keeps their angular momentum and does not pay for it: it loses exactly the change of E. With the lab energy the 045.0 dump gained 1e-3 Msun at the restart, with E 4e-4.
- Restart files of rotating runs have the entry `M1_rotating_frame`. Files without it are converted on reading: J and the flux in the gas frame are kept. Such a restart is not smooth: E grows from J/W^2 to J, 4e-4 Msun in 045.0, and the core contracts for a few ms. Collapse times should come from runs that use the new form from the start.

Angular momentum carried away by neutrinos and the shift of their energies with rotation are in `src/M1/M1_angmom.F90` (`M1_rotation_level = 2`), see `tests/m1_rotation/README.md`.

Tests: `tests/m1_rotation` calls `M1_frame`, `M1_implicitstep` and the conversion of old files and compares with exact boosts (vphi to 0.7, v to 0.4). With the old frame 10 of its 16 checks fail, by factors. Details in `tests/m1_rotation/README.md`. C11 and C12 test this term. `do_rotation` with vphi = 0 agrees with a run without rotation to 1e-12 after 20 steps. Lepton budget over 1.5 ms (`tests/m1_rotation/budget.py`; gas, neutrinos, outflow, infall), 045.0: 12% of the escaped leptons missing before, 1.4% now; without rotation (25 Msun, exploding) 5%. Without rotation the code is bit-identical to 6a3f586 over 20 steps with `-fp-model strict`; with the normal flags single values differ by rounding (at most 2e-11 of the largest value of a quantity, `mom_nu`; most 1e-13).

## Results and checks (2026-12-27)

20 Msun (`mesa20.short`), SFHo. On minus off at 100-150 ms after bounce, 12 / 18 groups: <E> nux -8.1 / -8.3%, L nux -1.8 / -1.9%, number of nux +6.9 / +7.0%, L anue +2.3 / +2.3%, <E> nue -0.9 / -1.0%, <E> anue -0.9 / -1.1%, gain heating +10 / +11%, shock radius +3.5 / +3.7%. Suppression (R3) changes these by less than 0.3 points. Runs that differ only in the time step agree to 0.15%.

**Centre.** With the new 12-group table the innermost 1-2 km (about 0.001 Msun in 1 km) are cooler with the flag on. Six on-off pairs that differ only in the phase 3 time step factor (0.50 to 0.45, from the same two states at 19 ms): central temperature -1.0 +- 0.1% at 40-60 ms and -2.3 +- 0.7% at 150-200 ms, every run with the flag on below every run with it off, but between -0.9% and -5% in the single pairs. Runs that lose fewer leptons from the centre are cooler (correlation of T and Ye -0.90). With the old 12-group table and with 18 groups the centre is 0.5-1% warmer instead. The term itself exchanges next to no energy there. So: a real tendency with this table, amplified by zone-scale differences between runs; cause not known. Inside 10 km the mean temperature is lower by 0.04-1% in all runs. The other results do not depend on it: 6+6 runs give <E> nux -7.54 +- 0.01%, L nux -1.08 +- 0.01%, heating +13.4 +- 0.04%, shock radius +4.11 +- 0.05% at 150-200 ms.

**Is the size right?** `montecarlo/`: Monte Carlo transport with exact two-body kinematics for nucleons and electrons, continuous energies and no closure, on the frozen profile 59 ms after bounce, against GR1D with frozen matter (`HYDRO=0 VORDER=0`). Change at 500 km by the energy exchange with nucleons (errors: scatter of 3-6 independent runs):

| | <E> | L | number |
|---|---|---|---|
| nux, no electron scattering: Monte Carlo | -20.8 +- 0.2% | -4.2 +- 0.2% | +20.9 +- 0.1% |
| GR1D 12 / 18 groups | -21.0 / -21.4% | -4.1 / -4.6% | +21.3 / +21.4% |
| nux, with electron scattering: Monte Carlo | -8.9 +- 0.1% | -4.5 +- 0.1% | +4.8 +- 0.1% |
| GR1D 12 / 18 groups | -9.2 / -9.4% | -4.7 / -5.0% | +5.0 / +4.9% |
| anue, no electron scattering: Monte Carlo | -0.64 +- 0.01% | +0.81 +- 0.09% | +1.46 +- 0.08% |
| GR1D 12 / 18 groups | -0.59 / -0.81% | +0.68 / +0.81% | +1.28 / +1.63% |
| anue, with electron scattering: Monte Carlo | -0.47 +- 0.02% | +0.61 +- 0.06% | +1.09 +- 0.06% |
| GR1D 12 / 18 groups | -0.47 / -0.57% | +0.58 / +0.65% | +1.05 / +1.23% |

(2026-12-28: anue added. The nux numbers replace earlier ones, -9.1 / -4.0 / +5.7% with and -20.9 / -3.7 / +21.8% without electron scattering: the Monte Carlo capped rare scatterings with a large energy gain, which left a closed box 1.1% too cold at T = 20 MeV and 0.1% at 5 MeV; now 0.03% at 20 MeV.) The frozen star leaves out the reaction of the gas: in the full runs L anue rises by 1.2% at this time and by 2.6% at 150-200 ms. nue have not been checked with the Monte Carlo.

The Monte Carlo reproduces the exact heating integral of the paper's Table I, NuLib's electron-scattering kernel to 0.1%, and Fermi-Dirac spectra in a closed box. It shares with GR1D the background, the absorption opacities and Eq. (4) of the paper. Keil, Raffelt & Janka (2003) find -8 to -15% in <E> with their own Monte Carlo.

**Origin of f > 1.** Budget of f per step in an instrumented copy, flag off, 18 groups, from f = 1 to the largest value 1.014 (r = 11 km, 0.22 ms after bounce): spatial flux +1.21, velocity part of the energy flux -1.09, matter -0.11, gravity part of the energy flux -5e-4, new v and closure +4e-4. So it is compression in the forming shock, where two large terms that should cancel are discretised differently; neither GR nor the frame conversion nor the Kompaneets term. This confirms the cause suspected in "Known limits".

**Closure.** Recomputing the Eddington factor between `M1_implicitstep` and `M1_Kompaneets` changes the result by at most 4e-4 of the on-off effect through bounce and 1e-4 at 59 ms. Not done.

**Tables.** The new 12-group table has bremsstrahlung for nue and anue and the virial correction, the 18-group table of 2021 and `NuLib_SFHo_noweakrates_12.h5` do not: above 1e14 g/cc their low-energy nue absorption is up to 1e4 times weaker.
On minus off with matching physics (`RunDir/R6_old12_k0`, `_k1` against the 18-group runs), 100-150 ms, 12 / 18 groups: <E> nux -8.1 / -8.3%, L nux -1.8 / -1.9%, number of nux +6.8 / +7.0%, L anue +2.2 / +2.3%, <E> anue -1.0 / -1.1%, gain heating +10.3 / +10.7%, shock radius +3.5 / +3.7%. The new 12-group table gives the same within 0.1 points: neither the number of groups nor the table matters for the effect.

**Effect of f > 1.** Moving everything above f = 1 to the next higher group after every step (number conserved) changes luminosities, mean energies and shock radius up to 10 ms after bounce by at most 0.002%, with 12 and 18 groups. GR1D's transport was left as it is.

## Fixes made to the existing M1 terms (2026-12-27)

Both routines now agree with a direct angular integral of the scattering term, boosted to the lab frame, to 1e-15. `m1-opt` has all the fixes below too, under other commit numbers; `master` has none.

| Commit | Problem | Effect |
|---|---|---|
| ff6699d | `local_dJdF` accumulated `local_dJdE` (implicit) | Jacobian only: 13% fewer iterations just after bounce, same solution to 1e-5 |
| 7422b40 | `W2 = 0` for `v_order=0` (explicit) | scattering source was zero; not used with `v_order=-1` |
| 361dfe4 | `X2` instead of `invX2` in the momentum source (explicit) | about 1% of it at v = 0.1, X = 1.3; zero at rest |
| ed57739 | momentum given to matter by scattering and pair terms too small by `alp` (both) | about 8% at 1e13, 15% at 3e14 g/cc after bounce |
| 37ca06a | thick part of `local_L` added four times, on top of a closure already in `local_M` (both) | momentum source off by 20-60% (explicit), 3-8% (implicit) for the spectra tested |
| 83d6bd0 | `local_dMdE`, `local_dMdF` lacked the factor 1/4 of nux (implicit) | Jacobian only: nux needed 6.0 iterations per solve just after bounce instead of 2.0, same solution to 1e-8 |
| 407741e | derivatives with respect to `local_Jbar`, `local_Hbar` missing for nux, which annihilates with itself (implicit, pair kernels only) | Jacobian only: slow or no convergence for strong pair coupling in a 6-group test; not run in GR1D |
| 5a90124 | flux row of group 2 divided by F instead of E when the lowest groups are in trouble (implicit energy coupling only) | Jacobian only |
| 4c1018d | `1+` instead of `1-` in the flux out of the top group (implicit energy coupling only) | that term 5 times too small with 12 groups, 9 times with 18 |

7422b40 to 37ca06a together changed, after 300 steps from dumps at 1.7 / 42 ms after bounce (implicit / explicit scattering): temperature by up to 0.14% / 0.008%, group-summed neutrino energy density by 0.8% / 0.1%. The effect on a full run is not known: run the flag-off model once with 03497af (`m1-opt` before the fixes) and once with the baseline before porting the fixes to `master`. The pair terms were corrected as well but not run in GR1D (no such kernels in the tables here).
