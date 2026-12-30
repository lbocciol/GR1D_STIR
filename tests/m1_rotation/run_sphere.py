#!/usr/bin/env python3
"""Runs the rotating sphere: Monte Carlo (one after the other, all cores) and M1 (several at a time with 4 threads each); results that
exist are kept.   run_sphere.py MCDIR M1DIR [mc|m1|all]     after make sphere. About 30 minutes on 64 cores.
MCDIR/mc_LAW_SPEED_EXPONENT_TAU (one line of JSON), M1DIR/m1_LAW_SPEED_EXPONENT_LEVEL_ZONES_GROUPS_TAU"""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
O = sys.argv[1] + "/"; D = sys.argv[2] + "/"; what = sys.argv[3] if len(sys.argv) > 3 else "all"
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), "build")
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count()))
for d in D, O: os.makedirs(d, exist_ok=True)


def run(cmd, out, key, **env):
    if os.path.exists(out) and key in open(out).read(): return
    r = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, OMP_PROC_BIND="false", **env))
    open(out, "w").write(r.stdout + r.stderr)


ROT = [(l, s) for l in "123" for s in ("0.1", "0.2", "0.4", "0.6")]
if what in ("mc", "all"):
    for e in "0", "2":
        for l, s, t in [("1", "0", "1")] + [(l, s, "1") for l, s in ROT] + [("1", "0", t) for t in ("0.25", "4")] + [(l, "0.4", t) for l in "123" for t in ("0.25", "4")]:
            n = 400000000 if t != "4" else 100000000
            run([B + "/mc_sphere", l, s, e, t, str(n)], O + "mc_%s_%s_%s_%s" % (l, s, e, t), '"mean"', OMP_NUM_THREADS=str(NCPU))
if what in ("m1", "all"):
    J = set()
    for e in "0", "2":
        for l, s in [("1", "0")] + ROT:
            for n in "80", "160", "320": J.add((l, s, e, "2", n, "18", "1"))
            if s in ("0", "0.4"):
                J.add((l, s, e, "2", "640", "18", "1"))
                for g in "9", "36", "72": J.add((l, s, e, "2", "160", g, "1"))
                for t in "0.25", "4":
                    for n in "160", "320": J.add((l, s, e, "2", n, "18", t))
            if s != "0":
                for v in "01": J.add((l, s, e, v, "160", "18", "1"))
    J = sorted(J, key=lambda j: -int(j[4]) ** 2 * int(j[5]))
    with ThreadPoolExecutor(max(1, NCPU // 4)) as p:
        list(p.map(lambda j: run([B + "/test_sphere", *j[:5]], D + "m1_" + "_".join(j), "mean energy", OMP_NUM_THREADS="4", SPHERE_GROUPS=j[5], SPHERE_TAU=j[6], SPHERE_FLOOR="0.02" if j[1] == "0.6" and j[2] == "2" else "0"), J))
print("DONE")
