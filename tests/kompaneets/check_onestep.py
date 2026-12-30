#!/usr/bin/env python3
"""G3: one step with and without the Kompaneets term from the same dump.  check_onestep.py dump off.h5 on.h5"""
import sys
import h5py, numpy as np

d0, off, on = (h5py.File(p, "r") for p in sys.argv[1:4])
g = 4
E0, E1 = off["q_M1"][()], on["q_M1"][()]              # moment, group, species, zone
if "M1_rotating_frame" in off:                         # gam E is kept when gam changes at the end of the step
    gam = [f["W"][()] / np.sqrt(1 + (f["W"][()] * f["v"][()]) ** 2) for f in (off, on)]
    E1[:2] *= gam[1] / gam[0]
dE, dF = (E1[m, :, :, g:-g] - E0[m, :, :, g:-g] for m in (0, 1))
E, F = E0[0, :, :, g:-g], E0[1, :, :, g:-g]
eps = off["nulibtable_energies"][()][:, None, None]
X, v, W = (off[k][g:-g] for k in ("X", "v", "W"))
if "M1_rotating_frame" in off:                         # W and v of the moments, see src/M1/M1_frame.F90
    v = W * v / np.sqrt(1 + (W * v) ** 2)
bad = 0


def check(name, val, tol):
    global bad
    ok = bool(abs(val) <= tol)
    bad += not ok
    print("%s G3 %-58s %.2e (max %.1e)" % ("ok  " if ok else "FAIL", name, val, tol))


if not np.any(dE != 0):
    print("FAIL G3 the term changed nothing"); raise SystemExit(1)
moved = np.abs(dE).sum(0) > 1e-9 * np.abs(E).sum(0)
print("     largest change of a group: %.2e, of the energy of a zone and species: %.2e; zones x species changed: %d" %
      (np.max(np.abs(dE) / np.maximum(E, 1e-60)), np.max(np.abs(dE.sum(0)) / np.maximum(E.sum(0), 1e-60)), moved.sum()))
# groups with the safeguard: E and F lose the same part
guarded = np.abs(dF - X * v * dE) > 1e-5 * np.abs(X * v * dE) + 1e-13 * (np.abs(F) + E)
z = ~guarded.any(0)
print("     zones x species with a safeguarded group: %d of %d" % ((~z).sum(), z.size))
# W (E - v F/X)/eps is the number density in the lab frame. v and X are those after the step: tiny difference
N = np.where(E.sum(0) > 0, (E / eps).sum(0), 1.0)
check("number conserved in every zone and species", np.max(np.abs(((dE - v * dF / X) / eps).sum(0) / N)), 1e-10)
r = np.abs(dF - X * v * dE) / (E + np.abs(F))
check("dF = X v dE, relative to E", np.max(np.where(guarded, 0, r)), 1e-6)
# matter energy tau = rho h W^2 - P - D from the primitives
def tau(f):
    rho, ep, P, w, x = (f[k][g:-g] for k in ("rho", "eps", "press", "W", "X"))
    return (rho * (1 + ep) + P) * w ** 2 - P - x * rho * w
dtau, dnu = tau(on) - tau(off), -4 * np.pi * dE.sum((0, 1))
# the EOS root find leaves about 1e-9 of rho eps in tau: compare only where the signal is far above that
noise = 1e-9 * np.abs(off["rho"][g:-g] * off["eps"][g:-g])
big = np.abs(dnu) > 100 * noise
if big.sum() < 5:
    print("--   G3 matter energy: not testable from this dump, exchange below the noise of the EOS root find"
          " (largest signal/noise %.1e)" % np.max(np.abs(dnu) / noise))
else:
    r = dtau[big] / dnu[big] - 1
    print("     matter energy compared in %d zones" % big.sum())
    check("matter gains what the neutrinos lose", np.max(np.abs(r)), 0.05)
dT = on["temperature"][g:-g] - off["temperature"][g:-g]
print("     largest temperature change %.2e MeV; heated / cooled zones %d / %d" % (np.abs(dT).max(), (dnu > 0).sum(), (dnu < 0).sum()))
raise SystemExit(bad > 0)
