#!/usr/bin/env python3
"""P15: transport opacity of the kernels (build/kappa_cli) against the elastic one in the NuLib table.

check_table.py kappa_cli [eos.h5 nulib.h5]     needs h5py. Where X_n + X_p > 0.99, group at 5.5 MeV.
"""
import subprocess, sys
from pathlib import Path
import numpy as np, h5py
root = Path(__file__).resolve().parents[2]
cli = sys.argv[1]
eosf = sys.argv[2] if len(sys.argv) > 2 else root / "../Tables/EOS/SFHo_low.h5"
nulf = sys.argv[3] if len(sys.argv) > 3 else root / "../Tables/NuLib/NuLib_SFHo_noweakrates_new_ng12.h5"
with h5py.File(nulf) as f:
    en = f["neutrino_energies"][()]
    ig = int(np.argmin(abs(en - 5.5)))
    rho, T, ye = (f[k][()] for k in ("rho_points", "temp_points", "ye_points"))
    kap = f["scattering_opacity"][ig]                    # species, ye, T, rho
with h5py.File(eosf) as f:
    lr, lt, y = f["logrho"][()], f["logtemp"][()], f["ye"][()]
    Xn, Xp = f["Xn"][()], f["Xp"][()]                    # ye, T, rho


def interp(tab, r, t, yy):
    def loc(ax, x):
        i = np.clip(np.searchsorted(ax, x) - 1, 0, len(ax) - 2)
        return i, (x - ax[i]) / (ax[i + 1] - ax[i])
    (i, a), (j, b), (k, c) = loc(y, yy), loc(lt, np.log10(t)), loc(lr, np.log10(r))
    return sum((a if di else 1 - a) * (b if dj else 1 - b) * (c if dk else 1 - c) * tab[i + di, j + dj, k + dk]
               for di in (0, 1) for dj in (0, 1) for dk in (0, 1))


ir, it, iy = np.meshgrid(*(np.arange(len(a)) for a in (rho, T, ye)), indexing="ij")
R, TT, Y = rho[ir], T[it], ye[iy]
ok = (R > 1e9) & (R < 5e14) & (TT > 1) & (TT < 60) & (Y > 0.05) & (Y < 0.5)
ir, it, iy, R, TT, Y = (a[ok] for a in (ir, it, iy, R, TT, Y))
xn, xp = interp(Xn, R, TT, Y), interp(Xp, R, TT, Y)
free = xn + xp > 0.99
ir, it, iy, R, TT, Y, xn, xp = (a[free] for a in (ir, it, iy, R, TT, Y, xn, xp))
inp = "\n".join("%.15e %.15e %.15e %.15e %.15e %.15e" % (*a, en[ig]) for a in zip(R, TT, Y, xn, xp))
out = np.array(subprocess.run([cli], input=inp, capture_output=True, text=True, check=True).stdout.split(), float).reshape(-1, 2)
bad = 0
print("%d table points, group at %.2f MeV" % (len(R), en[ig]))
for s, name, want in ((0, "nue", 0.999), (1, "anue", None), (2, "nux", 0.981)):
    r = kap[s, iy, it, ir] / out[:, 1]
    print("%-5s table/kernel with suppression: median %.4f, 1%%-99%% %.4f-%.4f, extremes %.4f-%.4f; without: median %.4f"
          % (name, np.median(r), *np.percentile(r, [1, 99]), r.min(), r.max(), np.median(kap[s, iy, it, ir] / out[:, 0])))
    if want:
        good = abs(np.median(r) - want) <= 0.005
        bad += not good
        print("%s P15 %s: median within 0.005 of %.3f" % ("ok  " if good else "FAIL", name, want))
raise SystemExit(bad > 0)
