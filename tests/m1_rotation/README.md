# Rotation in the M1 transport: tests

The equations, the reasons for them, the list of code changes and what is left out are in `docs/M1_rotation.pdf`. Two parts, switch
`M1_rotation_level`: 1 only the frame of the moments (`M1_frame.F90`), 2 (default) also the angular momentum of the neutrinos and the shift of
their energies (`M1_angmom.F90`). Without `do_rotation` nothing changes.

**Restart files.** Files of rotating runs without `M1_rotating_frame` or `L_M1` are converted when they are read. Such a restart is not smooth, collapse
times should come from runs that used the new form from the start. An older binary reads new files without a message, but wrongly.

## How to run

| Command | What it does |
|---|---|
| `make` | real M1 routines against exact Lorentz boosts, limits of the torque, conversion of old files. `make debug`, or `make FC=ifort FFLAGS=-O3 MODFLAG=-module B=build_ifort` |
| `make equations` | identities of the document with sympy; factor 1/gam with particles that know only lab time (`mc_clock.py`) |
| `make sphere`, then `run_sphere.py MCDIR M1DIR`, `compare_sphere.py MCDIR M1DIR`, `plot_sphere.py` | rotating sphere, M1 against a Monte Carlo in the lab frame, with zones, energy groups and optical depth varied; 30 minutes on 64 cores |
| `exact_sphere.py OUT` | exact solution for slow rotation along straight rays, no closure and no random numbers; 20 minutes on 40 cores per opacity law. With `STAR=profile` for a frozen star without gravity and infall |
| `closure_or_angmom.py DIR build`, `run`, `table`, `star` | M1 with its closure and/or its treatment of angular momentum replaced by the exact one (copy of the sources in DIR) |
| `phi_moments.py EXACT` | other treatments of the angular momentum, on paper only |
| `make sphere star`, then `run_star.py DIR prep NAME=DUMP`, `mc`, `m1`, and `compare_star.py DIR` | frozen real stars, M1 against Monte Carlo with gravity, infall and rotation; 2 hours on 64 cores |
| `compare_lab.py DIR [ZONES]` after `make sphere` | GR1D's M1 (rotating frame, no shear term) against M1 in the lab frame (`shibata_lab.py`): general equations of Shibata et al. 2011 (who do not treat rotation) applied to rotating gas, with F_phi. No code shared with GR1D |
| `shibata_lab.py LAW SPEED ZONES --rotating`, `time_dependent.py` | both frames with the same numerics: older and simpler schemes, sudden changes in time |
| `build/test_sphere 4 0.4 0.5 2 80` | rigid rotation in thermal equilibrium: no flux. Level 1 gives -1 |
| `budget.py RUNDIR` | lepton budget of a run from its restart files |

## Results, 2026-12-30

- All checks of `make` and `make equations` pass (gfortran, ifort, debug). With the old W and v errors are of order 1.
- Rotating sphere, largest speed 0.4 c, change against no rotation. M1 extrapolated to infinitely many zones (160 zones: at most 0.6 points away):

| Rotation, opacity | mean energy: Monte Carlo / level 2 | luminosity: Monte Carlo / level 2 | angular momentum loss, level 2 / Monte Carlo |
|---|---|---|---|
| rigid, constant | +9.9 / +9.1% | +13.5 / +12.9% | 0.92 |
| constant j outside, constant | +10.4 / +8.8% | +18.6 / +16.9% | 0.85 |
| fast thin layer, constant | +11.1 / +9.2% | +15.0 / +13.1% | 0.63 |
| rigid, ~ energy^2 | +8.9 / +9.1% | +9.5 / +10.1% | 1.03 |
| constant j outside, ~ energy^2 | +6.7 / +7.8% | +6.7 / +7.2% | 0.99 |
| fast thin layer, ~ energy^2 | +7.0 / +6.6% | +6.8 / +6.9% | 0.83 |

  At level 1 all changes of energy and luminosity are 0. (First version of this table: the Monte Carlo emitted only inside r = 20 and was up to 4.5% too faint.)
- Exact solution for slow rotation: agrees with the Monte Carlo in all 18 numbers within 1.6 standard deviations. M1 with the exact closure *and* the exact
  angular momentum agrees with it to 2% of the effect (constant opacity). The error of M1 is the treatment of angular momentum, not the closure.
- Frozen stars, change of luminosity by rotation, M1 / Monte Carlo (nue, anue, nux). Angular momentum loss of all species together, M1 / Monte Carlo:

| Star | nue | anue | nux | angular momentum loss |
|---|---|---|---|---|
| 045.0, 0.60 s | 0.8 / 0.6% | 1.0 / 0.7% | 2.2 / 1.9% | 1.00 |
| 045.0, 0.70 s | 2.0 / 1.4% | 2.5 / 1.8% | 5.3 / 4.9% | 0.99 |
| 16TI, 2.95 s | 15.2 / 8.9% | 16.4 / 10.5% | 20.1 / 17.6% | 0.96 |

  Too large for nue and anue, because all energy groups share one Fphi/E. For 045.0 this is less than 1% of the luminosity, for 16TI 6%.
- Lab frame against rotating frame (`compare_lab.py`): luminosity equal to 0.15% with 160 and 0.04% with 320 zones, angular momentum loss to 0.8% and 0.2%,
  E and F zone by zone to 0.4% and 0.2% (rms). The difference goes to zero with the grid.
- GR1D itself, 20 steps: without rotation bit-identical to 6a3f586 with strict floating point (normal flags: rounding, at most 2e-11); vphi = 0 against no
  rotation 2e-11; restart in the middle 1e-15; debug build clean on 045.0 and 16TI.
- Leptons not accounted for over 1.5 ms: 045.0 11.8% of the neutrino outflow before, 1.4% at level 1; a run without rotation 5.4%.

- 045.0 from the progenitor, black hole after bounce: old M1 366.7 ms, level 1 359.5, level 2 331.1, level 2 with Kompaneets 331.7. The core at collapse has
  cJ/GM^2 = 0.51 instead of 0.57. Angular momentum is conserved to 3e-5, energy as well as before, not better. Of the 36 ms up to about 7 can be the error of
  the energy loss through rotation (rough upper limit).

## Known limits

- One Fphi/E for all energy groups, see above. One equation per group removes most of this error in the star, but not in the test spheres. Not implemented.
- The shear term is too small where the mean free path is as large as the layer that shears (thin layer above: a third is missing).
- Rotation together with turbulence: `start.F90` stops with "Not yet tested".
