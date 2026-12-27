#!/usr/bin/env python3
"""Compare full runs (Part 7 of PLAN.md).

compare_runs.py [--log off.log on.log ..] off_dir on_dir [more_dirs]     first run = reference (flag off)
Prints averages over windows of post-bounce time, on minus off, and the failure criteria. Needs h5py.
"""
import argparse, re
from pathlib import Path
import h5py, numpy as np

WINDOWS = [(2, 10), (10, 20), (20, 50), (50, 100), (100, 150), (150, 200)]      # ms after bounce
SP = ("nue", "anue", "nux")

ap = argparse.ArgumentParser()
ap.add_argument("--log", nargs="*", default=[])
ap.add_argument("--tbounce", type=float, help="bounce time [s] if the output directory does not have it")
ap.add_argument("dirs", nargs="+")
a = ap.parse_args()


def load(d):
    r = {}
    with h5py.File(Path(d) / "dat.h5", "r") as f:
        s = f["scalars"]
        t = s["time"][()]
        def get(k, i=None):
            if k not in s:
                return None
            x = s[k][()] if i is None else s[k][i]
            return np.concatenate([np.full(len(t) - x.shape[-1], np.nan), x]) if x.shape[-1] < len(t) else x
        for i, n in enumerate(SP):
            r["L_" + n + " [1e51 erg/s]"] = get("M1_flux_lum", i) / 1e51
            r["Ldot_num_" + n + " [1e56/s]"] = get("M1_flux_numlum", i) / 1e56
            r["<E>_" + n + " [MeV]"] = get("M1_flux_aveenergy_fluid", i)
        r["net gain heating [1e51 erg/s]"] = get("M1_net_heating", 2) / 1e51
        sh = get("shock_radius_t")
        r["shock radius [km]"] = None if sh is None else sh / 1e5
        r["r(1e11) [km]"] = get("r_rho1e11") / 1e5
        r["rho_c [1e14 g/cc]"] = get("rho_c_t") / 1e14
        r["Ye_c"] = get("ye_c_t")
        r["T_c [MeV]"] = get("temperature_c_t")
        r["totalmass"] = get("totalmass")
        tb = float(np.ravel(s["tbounce"][()])[0]) if "tbounce" in s else a.tbounce
    if tb is None:
        raise SystemExit("%s: no bounce time, use --tbounce" % d)
    return t, tb, r


runs = [load(d) for d in a.dirs]
print("run             t_bounce [s]   end [ms after bounce]   NaN in output")
for d, (t, tb, r) in zip(a.dirs, runs):
    nan = [k for k, x in r.items() if x is not None and not np.all(np.isfinite(x[t > tb + 1e-3]))]
    print("%-15s %.6f       %7.2f                 %s" % (Path(d).name, tb, (t[-1] - tb) * 1e3, nan or "no"))

mean = {}
for lo, hi in WINDOWS:
    if any((t[-1] - tb) * 1e3 < hi - 0.2 for t, tb, r in runs):
        continue
    print("\n%d-%d ms after bounce %s" % (lo, hi, "".join("%14s" % Path(d).name[-13:] for d in a.dirs)) +
          "".join("  %12s" % (Path(d).name[-8:] + "-ref") for d in a.dirs[1:]))
    for k in runs[0][2]:
        v = []
        for t, tb, r in runs:
            m = (t > tb + lo * 1e-3) & (t <= tb + hi * 1e-3)
            v.append(np.nan if r[k] is None else np.nanmean(r[k][m]))
        mean[lo, k] = v
        print("%-28s" % k + "".join("%14.6g" % x for x in v) + "".join("  %+11.3f%%" % (100 * (x / v[0] - 1)) for x in v[1:]))

print("\nfailure criteria of the plan")
for i, d in enumerate(a.dirs[1:], 1):
    n = Path(d).name
    w = [lo for (lo, k) in mean if k == "<E>_nux [MeV]"]
    up = [lo for lo in w if mean[lo, "<E>_nux [MeV]"][i] > mean[lo, "<E>_nux [MeV]"][0]]
    print("%s %s: nux mean energy not raised %s" % ("FAIL" if up else "ok  ", n, "(windows from %s ms)" % up if up else ""))
    # totalmass drift against the reference, at equal time
    t0, tb0, r0 = runs[0]; t1, tb1, r1 = runs[i]
    lo, hi = max(t0[0], t1[0]), min(t0[-1], t1[-1])
    m = (t1 >= lo) & (t1 <= hi)
    dm = np.max(np.abs(r1["totalmass"][m] / np.interp(t1[m], t0, r0["totalmass"]) - 1))
    print("%s %s: totalmass drift against the reference %.1e (max 1e-4)" % ("ok  " if dm < 1e-4 else "FAIL", n, dm))
for f in a.log:
    txt = Path(f).read_text(errors="replace")
    c = {k: len(re.findall(p, txt)) for k, p in (("NaN", r"\bNaN\b"), ("no tolerance", "no tolerance after"),
         ("Kompaneets warnings", "warning: M1_Kompaneets"), ("ye unstable", "ye seems unstable"), ("EOS problem", "EOS PROBLEM"))}
    print("     %s: %s; last line: %s" % (Path(f).name, c, txt.strip().splitlines()[-1].strip()[:90]))
