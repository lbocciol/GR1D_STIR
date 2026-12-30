#!/usr/bin/env python3
"""GR1D's M1 in the rotating frame (test_sphere, level 3: no shear term) against M1 in the lab frame (shibata_lab.py, sin^2(theta) = 2/3).
compare_lab.py DIR [ZONES,...]: runs what is missing in DIR (after make sphere) and prints the differences."""
import os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np

H = os.path.dirname(os.path.abspath(__file__)); D = sys.argv[1] + "/"; Z = (sys.argv[2] if len(sys.argv) > 2 else "80,160").split(","); os.makedirs(D, exist_ok=True)
C = [("1", "0")] + [(l, s) for s in ("0.2", "0.4") for l in "123"]


def job(a):
    k, l, s, z = a; n = D + "%s_%s_%s_%s" % a
    if k == "lab":
        if not os.path.exists(n + ".npz"): subprocess.run([sys.executable, "-B", H + "/shibata_lab.py", l, s, z, n + ".npz", "0"], env=dict(os.environ, OMP_NUM_THREADS="1"))
    elif not os.path.exists(n):
        r = subprocess.run([H + "/build/test_sphere", l, s, "0", "3", z, n + "_prof", n + "_hist"], capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="4")); open(n, "w").write(r.stdout + r.stderr)


with ThreadPoolExecutor(int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count())) // 4) as p: list(p.map(job, sorted([(k, l, s, z) for k in ("lab", "m1") for l, s in C for z in Z], key=lambda a: -int(a[3]))))
def lab(l, s, z): return np.load(D + "lab_%s_%s_%s.npz" % (l, s, z))
def m1(l, s, z): return [float(x) for x in re.search(r"energy\s+(\S+)\s+mean energy\s+\S+\s+J\s+(\S+)", open(D + "m1_%s_%s_%s" % (l, s, z)).read()).groups()]
def smooth(h, c): return np.array([h[abs(h[:, 0] - x) <= 5, 1].mean() for x in c])


print("rotation law, speed, zones | effect of rotation on L in lab, L against lab | angular momentum loss / lab | E, F by zone, r < 60: rms, largest | switched on, t = 60 to 390")
for l, s in C[1:]:
    for z in Z:
        a, a0, b, b0 = lab(l, s, z), lab("1", "0", z), m1(l, s, z), m1("1", "0", z); p, p0 = (np.loadtxt(D + "m1_%s_%s_%s_prof" % (x, y, z)).T for x, y in ((l, s), ("1", "0"))); m = (p[0] > 12) & (p[0] < 60)
        d = np.concatenate([(p[1] / p0[1] / (a["Eobs"] / a0["Eobs"]))[m], (p[2] / p0[2] / (a["Fobs"] / a0["Fobs"]))[m]]) - 1; c = np.arange(60, 390, 5)
        h, h0 = (smooth(np.loadtxt(D + "m1_%s_%s_%s_hist" % (x, y, z)), c) for x, y in ((l, s), ("1", "0"))); q = h / h0 / (smooth(a["hist"], c) / smooth(a0["hist"], c)) - 1
        print(l, s, "%4s | %+6.2f%% %+.3f%% | %.4f | %.2f%% %.2f%% | %.2f%%" % (z, 100 * (a["L"] / a0["L"] - 1), 100 * (b[0] / b0[0] / (a["L"] / a0["L"]) - 1), b[1] / a["Jdot"], 100 * np.sqrt(np.mean(d ** 2)), 100 * abs(d).max(), 100 * abs(q).max()))
