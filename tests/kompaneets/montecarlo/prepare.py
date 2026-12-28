#!/usr/bin/env python3
"""Zones for mc_nux from a GR1D restart file: prepare.py dump.h5 eos.h5 nulib.h5 out.txt [r_in_km r_out_km] [iso T] [--anue]"""
import sys
import h5py, numpy as np
SP = 1 if "--anue" in sys.argv else 2          # species index: anue or nux
sys.argv = [a for a in sys.argv if a != "--anue"]
dump, eos, nul, out = sys.argv[1:5]
rin, rout = (float(x) for x in sys.argv[5:7]) if len(sys.argv) > 6 else (15., 500.)
iso = float(sys.argv[8]) if len(sys.argv) > 8 else None
LEN, RHO, AMU = 6.77140812e-6, 1.61930347e-18, 1.66053873e-24
SIG0, A2, V2 = 1.124e-44, 0.63615 ** 2, (0.25, 0.03742 ** 2)
with h5py.File(dump) as f:
    x = f["x1"][()] / LEN; rho = f["rho"][()] / RHO; T = f["temperature"][()]; ye = f["ye"][()]
    alp, X = f["alp"][()], f["X"][()]; eas = f["eas"][()][:, :, SP, :] * LEN         # emis/abs/scat, group, zone -> 1/cm
    width = f["nulibtable_ewidths"][()]
with h5py.File(nul) as f:
    e = f["neutrino_energies"][()]
    i, j, k = (int(np.argmin(np.abs(np.log(f[n][()] / v)))) for n, v in (("rho_points", 1e10), ("temp_points", 5.), ("ye_points", .05)))
    y0, r0 = f["ye_points"][k], f["rho_points"][i]
    corr = f["scattering_opacity"][:, SP, k, j, i] / (SIG0 * e ** 2 * r0 / AMU * ((V2[0] + 5 * A2) * (1 - y0) + (V2[1] + 5 * A2) * y0))
with h5py.File(eos) as f:
    lr, lt, y = f["logrho"][()], f["logtemp"][()], f["ye"][()]; XN, XP, MUE = f["Xn"][()], f["Xp"][()], f["mu_e"][()]
def interp(t, r_, t_, y_):
    s = 0
    ix = [(np.clip(np.searchsorted(a, v) - 1, 0, len(a) - 2), a) for a, v in ((y, y_), (lt, np.log10(t_)), (lr, np.log10(r_)))]
    fr = [(v - a[i]) / (a[i + 1] - a[i]) for (i, a), v in zip(ix, (y_, np.log10(t_), np.log10(r_)))]
    for c in np.ndindex(2, 2, 2):
        s = s + np.prod([fr[m] if c[m] else 1 - fr[m] for m in range(3)], axis=0) * t[tuple(ix[m][0] + c[m] for m in range(3))]
    return s
edge = np.zeros(len(x) + 1); edge[1:-1] = (x[1:] + x[:-1]) / 2
g = [m for m in range(4, len(x) - 4) if edge[m] >= rin * 1e5 and edge[m + 1] <= rout * 1e5]
with open(out, "w") as o:
    o.write("%d %d %d\n%s\n" % (len(g), len(e), SP + 1, " ".join("%.10e" % v for v in e)))
    # equilibrium occupation of GR1D: emissivity / absorption opacity, at the best resolved group (f near 0.1)
    conv = (2 * np.pi * 1.97326966e-11) ** 3 / (2.99792458e10 * (5.59424238e-55 / (LEN ** 3 * 2.03001708e5)) * LEN * width * 1.60217733e-6 * e ** 3)
    for m in g:
        etan = 0.
        if SP == 1:
            feq = np.clip(eas[0, :, m] / eas[1, :, m] * conv, 1e-300, 1 - 1e-15)
            q = int(np.argmin(np.abs(np.log(feq / .1))))
            etan = np.log(feq[q] / (1 - feq[q])) + e[q] / T[m]
            if iso:
                etan = -1.5
        xn, xp = float(interp(XN, rho[m], T[m], ye[m])), float(interp(XP, rho[m], T[m], ye[m]))
        nn, np_ = rho[m] * xn / AMU, rho[m] * xp / AMU
        eta = min(max(float(interp(MUE, rho[m], T[m], ye[m])) / (iso or T[m]), 0.1), 100.)     # limits of the kernel table
        kn = SIG0 * e ** 2 * ((V2[0] + 5 * A2) * nn + (V2[1] + 5 * A2) * np_) * corr
        rest = np.maximum(eas[2, :, m] - kn, 0) if xn + xp < 0.99 else 0 * e
        o.write(" ".join("%.8e" % v for v in (edge[m], edge[m + 1], iso or T[m], nn, np_, 1. if iso else alp[m], X[m], eta, etan, *eas[1, :, m], *eas[2, :, m], *rest)) + "\n")
print("zones %d, %.1f-%.1f km, rho at the inner edge %.2e, T %.2f, Xn+Xp there %.2f" % (len(g), edge[g[0]] / 1e5, edge[g[-1] + 1] / 1e5, rho[g[0]], T[g[0]], xn + xp))
