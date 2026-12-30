#!/usr/bin/env python3
"""Real stars: M1 and Monte Carlo on the same frozen profiles.   run_star.py DIR prep|mc|m1 [NAME=DUMP ...]      after make sphere star
prep: DIR/NAME_{rot,norot}_zZ_gG.txt from the restart files, and DIR/rin.json (radius per species below which the Monte Carlo does not start,
effective optical depth >= 20 for all groups above 5 MeV). mc, m1: results in DIR/out, existing ones are kept. About 1.5 hours on 64 cores."""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D, what = sys.argv[1:3]; B = os.environ.get("STAR_BIN", H + "/build")
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count())); os.makedirs(D + "/out", exist_ok=True)
GRID = [(1, 12), (1, 24), (1, 48), (2, 12), (4, 12), (2, 24)]
if what == "prep":
    R = {}; jobs = []
    for a in sys.argv[3:]:
        n, d = a.split("=")
        for z, g in GRID:
            for m in "rot", "norot": jobs.append([sys.executable, H + "/profile_from_dump.py", d, "%s/%s_%s_z%d_g%d.txt" % (D, n, m, z, g), "--zones", str(z), "--groups", str(g)] + (["--norot"] if m == "norot" else []))
    with ThreadPoolExecutor(4) as p: [print(r.stdout.strip(), r.stderr[-300:]) for r in p.map(lambda j: subprocess.run(j, capture_output=True, text=True, env=dict(os.environ, HDF5_USE_FILE_LOCKING="FALSE")), jobs)]
    for a in sys.argv[3:]:
        n = a.split("=")[0]; L = open("%s/%s_rot_z1_g12.txt" % (D, n)).read().split("\n"); nz, ng, ns = map(int, L[0].split()); e = np.array(L[1].split(), float)
        Z = np.array([l.split() for l in L[4:4 + nz]], float); R[n] = []
        for s in range(ns):
            ka, ks = (Z[:, 10 + ns + (k * ns + s) * ng:][:, :ng] for k in (0, 1)); t = np.cumsum((np.sqrt(3 * ka * (ka + ks)) * ((Z[:, 1] - Z[:, 0]) * Z[:, 4])[:, None])[::-1], 0)[::-1]
            R[n].append(float(Z[np.where(t[:, (e > 5) & (e < 100)].min(1) >= 20)[0][-1], 0]))
    print(R); json.dump(R, open(D + "/rin.json", "w"))


def run(cmd, out, **env):
    if os.path.exists(out) and '"mean"' in open(out).read(): return
    for f in "0", "0.02":                    # lowest group practically empty: again with SPHERE_FLOOR, see test_sphere.F90
        r = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, OMP_PROC_BIND="false", SPHERE_FLOOR=f, **env)); t = r.stdout + r.stderr
        if "changed twice" not in t: break
    open(out, "w").write(t + ("floor 0.02\n" if f != "0" else ""))


if what in ("mc", "m1", "m1r"):
    R = json.load(open(D + "/rin.json"))
if what == "mc":
    for z in 4, 1:
        for n in R:
            for m in "rot", "norot":
                for s in 0, 1, 2:
                    f = "%s_%s_z%d_g12" % (n, m, z); run([B + "/mc_star", "%s/%s.txt" % (D, f), str(s), "1e8" if s == 2 else "2e8", str(R[n][s])], "%s/out/mc_%s_s%d" % (D, f, s), OMP_NUM_THREADS=str(NCPU))
if what in ("m1", "m1r"):                    # m1r: the same from the small cases upward, for a second job
    J = [(n, m, z, g, s, v) for n in R for m in ("rot", "norot") for z, g in GRID for s in (0, 1, 2) for v in ("0123" if m == "rot" and (z, g) == (1, 12) else "2")]
    J.sort(key=lambda j: (j[2] ** 2 * j[3]) * (1 if what == "m1r" else -1))
    def go(j):
        f = "%s_%s_z%d_g%d" % j[:4]; run([B + "/test_sphere", "9", "0", "6000", j[5], "1"], "%s/out/m1_%s_s%d_l%s" % (D, f, j[4], j[5]), OMP_NUM_THREADS="4", STAR_PROFILE="%s/%s.txt" % (D, f), STAR_SPECIES=str(j[4]))
    with ThreadPoolExecutor(max(1, NCPU // 4)) as p: list(p.map(go, J))
print("DONE")
