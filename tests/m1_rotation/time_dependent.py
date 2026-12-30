#!/usr/bin/env python3
"""Rotating against lab frame while things change in time (sphere of shibata_lab.py, speed 0.4). Omega doubles between t = 600 and 600+T;
the scattering layer has radius 25, so T = 25 is one light crossing time. Or the source is switched on at t = 0. Printed: largest difference of
the luminosity at r = 70 in per cent, averaged over 10 time units, because the flux of both solvers jitters by 0.1 to 0.2% from step
to step. Schemes as in shibata_lab.rotating.      time_dependent.py [ZONES]"""
import sys
from multiprocessing import Pool
import numpy as np
import shibata_lab as S

nz = int(sys.argv[1]) if len(sys.argv) > 1 else 80
K = ("steady", "new", "exact")


def job(a):
    kind, law, sp, T = a
    ramp = (lambda t: 0.5 + 0.5 * min(1.0, max(0.0, (t - 600.0) / T))) if T else None; kw = dict(tend=700.0 + 2 * T if T else 350.0, ramp=ramp)
    h = (S.solve(law, sp, nz, ntheta=0, **kw) if kind == "lab" else S.rotating(law, sp, nz, kind, **kw))["hist"]
    c = np.arange(60 if not T else 560, h[-1, 0] - 5, 5); return a, (c, np.array([h[abs(h[:, 0] - x) <= 5, 1].mean() for x in c]))


if __name__ == "__main__":
    J = [(k, l, 0.4, T) for l in (1, 2, 3) for T in (0, 25, 100) for k in ("lab",) + K] + [(k, 1, 0.0, 0) for k in ("lab",) + K]; J.sort(key=lambda a: -a[3])
    with Pool(4) as p: R = dict(p.map(job, J, 1))
    for l in (1, 2, 3):
        for T in (0, 25, 100):
            o = []
            for k in K:
                c, L = R["lab", l, 0.4, T]; q = R[k, l, 0.4, T][1] / L
                if T: q = q / q[c < 596].mean()
                else: q = q / (R[k, 1, 0.0, 0][1] / R["lab", 1, 0.0, 0][1])
                o.append(100 * abs(q - 1).max())
            print("law %d %-24s largest difference: steady %.2f%%, new %.2f%%, exact %.2f%%" % (l, "Omega doubles in %d," % T if T else "source switched on,", *o))
