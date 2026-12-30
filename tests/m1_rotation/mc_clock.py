#!/usr/bin/env python3
"""Does a zone advance by dt or by dt/gam?  Independent of the Fortran code and of its unit test.
Gas moves along y (the rotation) with constant speed beta, everything varies along x (the radius). Particles are created, fly and
are absorbed in the lab, with lab time only. Emission: isotropic in the gas frame, s per four-volume, only in |x| < 1. The moments
of the observer who moves with the gas come from T^ab of the particles. Measured: the factor f in
   d(E' + beta F'y) = f dt (s - k E' - dF'x/dx)      exact, must be 1/gam
   dE'              = f dt (s - k E' - dF'x/dx)      what M1 does, without the flux along the rotation F'y
once with a source that is switched on (changes within a mean free path) and once with one that grows slowly.  (energy 1, c = 1)"""
from multiprocessing import Pool
import numpy as np


def case(a):
    beta, slow = a
    rng = np.random.default_rng(3); n = 1_500_000; nb = 8
    k, t1, dt = (4.0, 4.0, 1.0) if slow else (0.7, 1.0, 0.5)
    T, gam = t1 + dt, 1 / np.sqrt(1 - beta ** 2)
    edges = np.linspace(-2, 2, nb + 1); vol = edges[1] - edges[0]
    te = T * (np.sqrt(rng.random(n)) if slow else rng.random(n))     # source s = t or s = 1
    stot = T ** 2 / 2 if slow else T
    w = 2.0 * stot / n / vol
    x, mu, ph = rng.uniform(-1, 1, n), rng.uniform(-1, 1, n), rng.uniform(0, 2 * np.pi, n)
    ny = np.sqrt(1 - mu ** 2) * np.cos(ph)                            # direction in the gas frame
    D = gam * (1 + beta * ny); lx = mu / D                            # lab energy, lab direction
    life = rng.exponential(1 / k, n) * D                              # lab path length to absorption

    def E(t):
        l = t - te; on = (l > 0) & (l < life); y = x[on] + lx[on] * l[on]
        return [np.histogram(y, edges, weights=q[on])[0] * w for q in (1 / D, ny / D)]      # T'00, T'0y = p'0 p'i/p0 per lab volume

    # exact time integrals in [t1, T]: energy absorbed per bin and p'0 carried through each edge
    a0, a1 = np.maximum(te, t1), np.minimum(te + life, T); ok = a1 > a0
    dead = (te + life > t1) & (te + life < T)
    absorbed = np.histogram((x + lx * life)[dead], edges)[0] * w
    xa, xb = (x + lx * (a0 - te))[ok], (x + lx * (a1 - te))[ok]
    F = np.array([((xa < e) & (xb >= e)).sum() - ((xa >= e) & (xb < e)).sum() for e in edges]) * w
    src = np.histogram(x[te > t1], edges)[0] * w
    rhs = src - absorbed - np.diff(F)
    (e0, f0), (e1, f1) = E(t1), E(T)
    fit = lambda d: np.sum(d * rhs) / np.sum(rhs ** 2)
    return "beta %.2f  source %-11s  1/gam %.4f   with F'y %.4f   E' alone %.4f" % (
        beta, "slow" if slow else "switched on", 1 / gam, fit(e1 - e0 + beta * (f1 - f0)), fit(e1 - e0))


if __name__ == "__main__":
    with Pool(4) as p:
        print("\n".join(p.map(case, [(b, s) for s in (False, True) for b in (0.0, 0.3, 0.55, 0.7)])))
