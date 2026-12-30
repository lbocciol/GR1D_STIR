# Rotation in the M1 transport

Changes to M1 for runs with `do_rotation = 1`. Without rotation nothing changes. Written 2026-12-28; collapse times and
luminosities from full runs are still to come (last section).

## The problem

The hydro has 1/W^2 = 1 - v^2 - 2/3 vphi^2, with v the radial velocity (`con2prim.F90`). M1 took this W together with v alone,
in the closure, the fluxes, the energy coupling and the interactions. All its formulas are radial Lorentz boosts and need

    a = W^2 (1 - v^2) = 1.

With rotation a > 1. Compared with exact boosts, for the same gas and neutrinos:

| | too large by |
|---|---|
| change of J by emission and absorption | a^2 |
| heating and cooling of the gas | a |
| drag of the gas on the neutrino flux | a^2 |

M1 also brought J = W^2 (E - ...) into equilibrium, so E in the trapped region was too small, by 1/W^2 for gas without radial
velocity.

a in dumps, at 1e11 to 1e13 g/cc: 1.01-1.07 in the earliest AD22 dumps, up to 1.20 in the latest, 1.37-1.39 in 16TI.

## The method

E, F and P are now the moments seen by an observer who moves with vphi but not with v. For this observer the gas moves only
radially, with

    W_M1   = sqrt(1 + W^2 v^2)
    gam_M1 = W / W_M1              (the Lorentz factor of the rotation)
    v_M1   = gam_M1 v = W v / W_M1

Then W_M1^2 (1 - v_M1^2) = 1 and every formula of M1 holds as it is, with W_M1 and v_M1 instead of W and v.

**The factor 1/gam.** The time step of the code is not changed: all zones take the same dt, set as before. What changes is how much E
and F change in this dt. The number of neutrinos per lab volume is gam times the number E'/eps the observer sees, the radial flux F' and the
number s of neutrinos emitted per four-volume are the same in both frames, so

    d(gam E')/dt = s - k E' - div F'        and with gam constant        dE' = (dt/gam) (s - k E' - div F').

This is time dilation: in the lab time dt only dt/gam passes for the observer. The factor belongs to flux, energy coupling and interactions
alike. In the interactions only, steady luminosities from rotating layers would be too low by 1/gam. `mc_clock.py` checks it without any
of the formulas of the code: particles that fly in the lab, with lab time only, through moving gas. Measured factor for speeds of 0.3, 0.55 and
0.7: 0.9539, 0.8352, 0.7141 = 1/gam, exact if the flux along the rotation F'phi is counted, within 0.6% without it, as in M1.

**Conservation.** The number of neutrinos per lab volume is gam W_M1 (E - v_M1 F/X)/eps. So gam E and gam F are what is
conserved, and when gam of a zone changes, E and F are rescaled to keep them.

**Exchange with the gas.** Per lab volume and time the gas gets the leptons and the radial momentum as before, and the energy
divided by gam. With the four-force (G^t, G^r) in the frame of the observer, the heat in the gas frame at fixed angular momentum is

    W (G^t/gam - v G^r) = W_M1 (G^t - v_M1 G^r),

which is exactly the heating rate in the gas frame. The gas loses exactly the energy that E gains.

**Metric.** The density, pressure and momentum of the gas in dm/dr, dm/dt and dphi/dr keep the full W and v of the hydro. Time
derivatives of the metric get a factor gam, because M1 counts the time of the observer. `energy_nu`, `mom_nu` and `press_nu` stay the plain
sums of E, F and P. The lab energy would add the rotational energy of the neutrinos, but the gas does not pay for it (it keeps their
angular momentum), so this energy would come from nothing. In the 045.0 dump the lab value added 1e-3 Msun at the restart, E adds 4e-4.

## What changed in the code

| File | Change |
|---|---|
| `M1/M1_frame.F90` (new) | `M1_frame(keep_number)`: W_M1, v_M1, gam_M1, also at the interfaces; rescales E and F when gam changes. `M1_convert_old_restart` |
| `GR1D_module`, `allocate_vars`, `initialize_vars`, `Makefile` | the new arrays and the new file |
| `Step.F90`, `driver.F90` | call `M1_frame` before the M1 step and after each step; `v_prev` stores v_M1 |
| `M1_closure.F90` | W_M1, v_M1 |
| `M1_explicitterms.F90` | W_M1, v_M1 in wave speeds, Peclet number, diffusive and advected flux, energy coupling, inelastic scattering; dt/gam |
| `M1_implicitstep.F90` | W_M1, v_M1 and dt/gam; full W and v in the terms with the mass current of the gas |
| `M1_conservativeupdate.F90` | energy given to the gas divided by gam |
| `restart_H5.F90` | writes the entry `M1_rotating_frame`; converts older files |

Without `do_rotation` the arrays are copies of W and v, and gam = 1.

The Kompaneets term (`M1_Kompaneets.F90`) uses the same W_M1, v_M1 and dt/gam. That belongs to the commit of that term.

## Old restart files

A file of a rotating run without `M1_rotating_frame` is converted when it is read, with a message in the output. J and the flux in the
gas frame are kept, E, F and P are made from them. Such a restart is not smooth: the trapped neutrinos get more energy (from J/W^2 to
J), the gravitational mass jumps (045.0: 4e-4 Msun) and the core contracts for a few ms. Near the maximum mass this brings the collapse
forward. **Collapse times should come from runs that used the new form from the start.** A dump written by the new code should not be
read by an older binary: that one takes E and F for the old moments, without a message.

## Left out, as before

- Angular momentum carried away by neutrinos. The gas keeps it.
- The Doppler shift between layers that rotate differently, and the centrifugal term on the radial flux. Together they replace phi by
  phi - ln gam. Mean energies at infinity are affected by about gam: 1-3% in most AD22 dumps, up to 18% in 16TI.

- The flux along the rotation F'phi that the observer sees where the neutrinos change within a mean free path (0.6% of the rate above).

The first two can be added without changing the scheme.

## Tests

`make -C tests/m1_rotation` calls the real `M1_frame`, `M1_implicitstep` and `M1_convert_old_restart` for 2000 random states (vphi to
0.7, v to 0.4) and compares with four-forces made in the gas frame and boosted exactly.

| Test | Result |
|---|---|
| heat, four-force, radial momentum, leptons | 1e-9 or better (error of the finite step) |
| gam E, gam F kept; energy lost by the gas = gained by E | 1e-15 |
| same test with the old W and v | 10 of 16 checks fail, errors of order 1 |
| no rotation, 20 steps against 6a3f586, `-fp-model strict` | bit-identical |
| the same with normal flags | rounding: at most 2e-11 of the largest value of a quantity, mostly 1e-13 |
| `do_rotation = 1` with vphi = 0 against `do_rotation = 0`, 20 steps | 1e-12 |
| debug build (bounds, invalid operations, division by zero), 045.0 and 16TI | clean |

Lepton budget over 1.5 ms after a restart from old dumps, inside 480 km (`budget.py RUNDIR`):

| not accounted for | old M1 | new M1 |
|---|---|---|
| 045.0, part of the neutrino outflow | 11.8% | 1.4% |
| 16TI, part of the trapped neutrinos | 0.77% | 0.36% |
| 25 Msun without rotation, part of the neutrino outflow | 5.4% | the same |

`mc_clock.py` (2 s): the factor 1/gam, see above.

## Not known yet

- How luminosities, mean energies and collapse times change. 045.0 runs from the progenitor with old and new M1.
- Whether the total energy is conserved better over a full run. The short runs from old dumps cannot show it: after the jump the core
  is still settling, and the drift is 2 to 5 times that of the old M1.
- Rotation together with turbulence: `start.F90` stops with "Not yet tested". Not touched.
- 16TI from an old dump forms a black hole 2.4 ms after the restart instead of 4.7 ms. How much of this is the jump is not known.
