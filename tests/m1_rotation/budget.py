#!/usr/bin/env python3
"""Lepton budget of a run with or without rotation, and the equilibrium at high density.  budget.py RUNDIR [R in km]
Inside R (480 km): change of the leptons in gas and neutrinos + what flowed out with both, from all restart files."""
import sys, glob
import h5py, numpy as np

AMU, G = 1.66053873e-24 * 5.02765209e-34, 4             # mass unit of the code; ghost zones
KM, RHO, TIME = 6.77140812e-6 * 1e5, 1.61930347e-18, 2.03001708e5
R = float(sys.argv[2]) if len(sys.argv) > 2 else 480.0


def read(p):
    f = h5py.File(p, "r")
    x1, X, W, v, rho, ye, alp = (f[k][G:-G] for k in ("x1", "X", "W", "v", "rho", "ye", "alp"))
    q, qf, eas = (f[k][()][..., G:-G] for k in ("q_M1", "q_M1_fluid", "eas"))
    eps = f["nulibtable_energies"][()][:, None]
    ri = [0.0]
    for x in x1:
        ri.append(2 * x - ri[-1])                       # x1 is the middle of a zone
    vol = 4 * np.pi / 3 * np.diff(np.array(ri) ** 3)
    new = "M1_rotating_frame" in f                      # W, v and gam of the moments, see src/M1/M1_frame.F90
    Wr = np.sqrt(1 + (W * v) ** 2) if new else W
    vr, gam = (W * v / Wr, W / Wr) if new else (v, 1.0)
    E, F, P = q[0], q[1] / X, q[2] * q[0] / X ** 2
    net = lambda a: (a[:, 0] - a[:, 1])                 # nue - anue
    n = 4 * np.pi * AMU * (gam * Wr * net(E - vr * F) / eps).sum(0)     # number per lab volume
    fl = 4 * np.pi * AMU * (Wr * net(F - vr * P) / eps).sum(0)          # number flux, the same for both observers
    k = np.searchsorted(x1, R * KM)
    area = 4 * np.pi * x1[k] ** 2 * alp[k]
    z = rho > 1e14 * RHO
    b = eas[0][3, 0, z] / eas[1][3, 0, z]
    return dict(t=f["time"][0], new=new, nu=(n * X * vol)[:k + 1].sum(), gas=(rho * W * X * ye * vol)[:k + 1].sum(),
                fnu=area * fl[k], fgas=area * (rho * W * v * ye)[k], a=(W ** 2 * (1 - v ** 2))[z], eq=qf[0][3, 0, z] / b)


s = []
for d in sorted((read(p) for p in glob.glob(sys.argv[1] + "/restart*.h5")), key=lambda d: d["t"]):
    if not s or d["t"] > s[-1]["t"]:
        s.append(d)
out = {k: sum(0.5 * (a[k] + b[k]) * (b["t"] - a["t"]) for a, b in zip(s[:-1], s[1:])) * TIME for k in ("fnu", "fgas")}
dn, dg = (s[-1][k] - s[0][k] for k in ("nu", "gas"))
rest = dn + dg + out["fnu"] + out["fgas"]
print("%s: %.2f ms, %d files, frame %s" % (sys.argv[1], (s[-1]["t"] - s[0]["t"]) * 1e3, len(s), "new" if s[-1]["new"] else "old"))
print("  leptons in Msun: neutrinos %+.3e, gas %+.3e, out with neutrinos %+.3e, out with gas %+.3e" % (dn, dg, out["fnu"], out["fgas"]))
print("  not accounted for %+.2e = %.1f%% of the neutrino outflow, %.2f%% of the %.2e in trapped neutrinos" % (
    rest, 100 * abs(rest / out["fnu"]), 100 * abs(rest / s[0]["nu"]), s[0]["nu"]))
print("  above 1e14 g/cc: a = W^2 (1-v^2) %.3f to %.3f, J/equilibrium of nue in group 4 %.3f to %.3f" % (
    s[-1]["a"].min(), s[-1]["a"].max(), s[-1]["eq"].min(), s[-1]["eq"].max()))
