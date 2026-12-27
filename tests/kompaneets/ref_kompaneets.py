#!/usr/bin/env python3
"""Reference for the Kompaneets tests: exact collision integral and an independent port of the scheme.

Needs numpy only. Writes reference/heating.dat and reference/flux.dat (read by test_flux) and runs
the tests A1-A3, A5-A7 and A12, A13 of PLAN.md. Exit code 1 if one fails.
"""
import os
import numpy as np

M = 939.0
HBARC = 1.97326966e-11            # MeV cm
MEV = 1.60217733e-6               # erg
G2 = 1.55e-33                     # cm^3 MeV^-2 s^-1, the paper's (2.4% low) value: tests only
CL = 2.99792458e10
SIGMA0 = 2 * G2 / (3 * np.pi * CL)
V2 = np.array([0.25, (0.5 - 2 * 0.23129) ** 2])   # n, p
A2 = (1.2723 / 2) ** 2
D = 1 - np.sqrt(1 - 0.4 ** 2)
RHO, YE = 1e10, 0.2
NTOT = RHO / (M * MEV / CL ** 2)
NN = np.array([1 - YE, YE]) * NTOT
CASES = [(T, Tn) for T in (1., 2., 3.) for Tn in (3.5, 4.5, 5.5)]
# paper, Table I [%] and Table II [erg/g/s]
TAB1 = np.array([[13.1, -1.0, -.7], [17.3, -2.1, -1.8], [21.6, -3.4, -3.3], [10.9, -.8, -.5], [15.2, -1.8, -1.5],
                 [19.5, -3.0, -2.8], [8.8, -.6, -.2], [13.2, -1.4, -1.0], [17.5, -2.4, -2.3]])
TAB2 = np.array([[1.20e18, 1.18e18], [7.29e18, 7.14e18], [3.01e19, 2.91e19], [7.36e17, 7.30e17], [5.32e18, 5.23e18],
                 [2.39e19, 2.32e19], [2.58e17, 2.56e17], [3.27e18, 3.23e18], [1.74e19, 1.70e19]])
gl = np.polynomial.legendre.leggauss


def nodes(n, a, b):
    x, w = gl(n)
    a, b = np.asarray(a, float), np.asarray(b, float)
    return (a + b)[..., None] / 2 + (b - a)[..., None] / 2 * x, (b - a)[..., None] / 2 * w


def fd(Tn):
    return lambda e: D / (np.exp(np.minimum(e / Tn, 700)) + 1)


def gauss(e0, s=5.0):
    return lambda e: 0.5 * np.exp(-(e - e0) ** 2 / (2 * s * s))


def heating(f, T, emax, m=M, blocking=1.0, h=0.0, k=0.0, n=(96, 16, 64)):
    """Exact heating [MeV cm^-3 s^-1]: sum of omega f (1-f') over all scatterings, Eqs. (8) and (4).

    ff' is multiplied by blocking*(1 + 3 h^2 mu + 5 k^2 P2(mu)): the angle average for a distribution
    whose Legendre moments are h and k in every group."""
    e, we = nodes(n[0], 0., emax)
    y, wy = nodes(n[1], 0., np.sqrt(2.))
    e, we = e[:, None, None], we[:, None, None]
    y, wy = y[None, :, None], wy[None, :, None]
    mu = 1 - y * y
    q0 = e * np.sqrt(2.) * y
    w0, sig = q0 ** 2 / (2 * m), q0 * np.sqrt(T / m)
    om, wo = nodes(n[2], -(8 * sig + w0)[..., 0], np.minimum(8 * sig + w0, e)[..., 0])
    ep = e - om
    q = np.sqrt(np.maximum(om ** 2 + 2 * e * ep * y * y, 1e-300))
    # S/n, Eq. (4)
    S = np.sqrt(2 * np.pi * m / T) / q * np.exp(-m / (2 * T) * (-om / q + q / (2 * m)) ** 2)
    u = sum(NN[i] * ((1 + mu) * V2[i] + (3 - mu) * A2) for i in (0, 1))
    ang = blocking * (1 + 3 * h * h * mu + 5 * k * k * (1.5 * mu ** 2 - 0.5))
    F = f(e) * (1 - ang * f(ep))
    return 4 * np.pi / (2 * np.pi * HBARC) ** 3 * G2 / (2 * np.pi) ** 2 * \
        np.sum(we * wy * 2 * y * wo * e ** 2 * ep ** 2 * om * u * S * F)


def exact_flux(f, T, edges, m=M, n=(48, 24, 48)):
    """Exact net number flux through the edges towards lower energy, same units as F of the scheme
    [MeV^3 s^-1]. Its integral over the edge energy is the heating."""
    out = []
    for e in edges:
        wmax = 2 * e * e / m + 9 * 2 * e * np.sqrt(T / m)
        x, wx = nodes(n[0], 0., np.sqrt(wmax))
        om, wom = x * x, 2 * x * wx
        s, ws = nodes(n[1], np.zeros_like(om), om)
        e1 = e + s                                    # above the edge
        e2 = e1 - om[:, None]                         # below it
        good = e2 > 0
        e2 = np.where(good, e2, 1e-30)
        q, wq = nodes(n[2], om[:, None] * np.ones_like(e1), e1 + e2)
        mu = 1 - (q ** 2 - om[:, None, None] ** 2) / (2 * e1 * e2)[..., None]
        ex = np.exp(-m / (2 * T) * (-om[:, None, None] / q + q / (2 * m)) ** 2)
        u = sum(NN[i] * ((1 + mu) * V2[i] + (3 - mu) * A2) for i in (0, 1))
        K = np.sqrt(2 * np.pi * m / T) * np.sum(wq * ex * u, axis=-1) * e1 * e2 * good
        net = f(e1) * (1 - f(e2)) - np.exp(-om / T)[:, None] * f(e2) * (1 - f(e1))
        out.append(G2 / (2 * np.pi) ** 2 * np.sum(wom[:, None] * ws * K * net))
    return np.array(out)


# --- port of the scheme, written from Part 2 of the plan, not from the Fortran -------------------

def grid_fine(Tn, n=4000):
    b = np.linspace(0, 45 * Tn, n + 1)
    return b, (b[1:] + b[:-1]) / 2


def grid_log12():
    b = np.geomspace(2, 120, 13)
    return b, np.sqrt(b[1:] * b[:-1])


def grid_gr1d():
    r = 1.496598806
    b = np.concatenate([[0, 2, 4], 4 + 2 * np.cumsum(r ** np.arange(1, 11))])
    return b, (b[1:] + b[:-1]) / 2


def scheme_flux(f, T, b, c, icorr, m=M, bl=1.0):
    """edge flux [MeV^3 s^-1] and centre spacing"""
    e, h = b[1:-1], np.diff(c)
    Gam = 0
    for i in (0, 1):
        dl = (V2[i] - A2) / (V2[i] + 3 * A2)
        a, bb = 8 * (2 - dl) / (3 - dl), (50 - 22 * dl) / (3 - dl)
        R = [1, np.maximum(0, 1 - a * e / m + bb * T / m), (1 + bb * T / m) / (1 + a * e / 2 / m) ** 2][icorr]
        Gam = Gam + CL * e ** 4 / m * SIGMA0 * (V2[i] + 5 * A2) * NN[i] * e ** 2 * R
    F = np.clip(f(c), 1e-90, 1 - 1e-12)
    psi = np.log(F / (1 - F))
    fL, fR = F[:-1], F[1:]
    d = np.clip(np.diff(psi), -8, 5)
    pL = np.where(fL >= fR, psi[:-1], psi[1:] - d)
    sg = lambda p: 1 / (1 + np.exp(-p))
    fLp, fRp, fI = sg(pL), sg(pL + d), sg(pL + (e - c[:-1]) / h * d)
    z = h / T
    Y = d + z
    B = np.where(np.abs(Y) < 1e-6, 1 + Y / 2, Y / -np.expm1(-np.where(Y == 0, 1, Y)))
    gh = Gam * T / h * B * fI * (1 - fI) / (fRp * (1 - fLp))
    return gh * (fR * (1 - bl * fL) - np.exp(-z) * fL * (1 - bl * fR)), h


def scheme_heating(*a, **k):
    F, h = scheme_flux(*a, **k)
    return 4 * np.pi / (2 * np.pi * HBARC) ** 3 * np.sum(F * h)


FAIL = 0


def check(name, val, tol):
    global FAIL
    ok = bool(np.all(np.abs(val) <= tol))
    FAIL += not ok
    print("%s %-62s %.3g (max %.3g)" % ("ok  " if ok else "FAIL", name, np.max(np.abs(val)), tol))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(here + "/reference", exist_ok=True)
    unit = MEV / RHO                                   # MeV/cm^3/s -> erg/g/s
    exact = np.array([heating(fd(Tn), T, 45 * Tn) for T, Tn in CASES])
    exact2 = np.array([heating(fd(Tn), T, 45 * Tn, n=(140, 24, 96)) for T, Tn in CASES])
    check("quadrature converged", exact / exact2 - 1, 1e-5)
    with open(here + "/reference/heating.dat", "w") as o:
        o.write("# T  T_nu [MeV]  exact heating [erg/g/s], G^2 = 1.55e-33, Ye = 0.2\n")
        for (T, Tn), q in zip(CASES, exact):
            o.write("%.1f %.1f %.10e\n" % (T, Tn, q * unit))
        for e0 in (10., 20.):
            o.write("%.1f %.1f %.10e\n" % (1., -e0, heating(gauss(e0), 1., e0 + 45) * unit))

    err = lambda g, ic: np.array([100 * (scheme_heating(fd(Tn), T, *(g(Tn) if g is grid_fine else g()), ic) / q - 1)
                                  for (T, Tn), q in zip(CASES, exact)])
    tab = [np.array([err(g, ic) for ic in (0, 1, 2)]).T for g in (grid_fine, grid_log12, grid_gr1d)]
    print("T T_nu  exact Q/rho   fine | log12 | GR1D, icorr 0 1 2 [%]")
    for i, (T, Tn) in enumerate(CASES):
        print("%g %g  %.4e " % (T, Tn, exact[i] * unit) + " | ".join(" ".join("%6.2f" % x for x in t[i]) for t in tab))
    check("A1 Table I without lambda, fine grid [points]", tab[0][:, 0] - TAB1[:, 0], 0.6)
    check("A2 Table I with lambda, fine grid [points]", tab[0][:, 1] - TAB1[:, 1], 0.6)
    check("A3 Table I coarse bins, log12 [points]", tab[1][:, 1] - TAB1[:, 2], 0.5)
    check("A5 GR1D grid, default correction [%]", tab[2][:, 2], 4)
    check("A6 Table II, exact and with lambda", np.array([exact * unit, exact * unit * (1 + tab[0][:, 1] / 100)]).T / TAB2 - 1, 0.01)

    # A7: Fig. 1, exact degenerate structure function against Eq. (4), per nucleon and MeV
    T, bad = 3., 0.
    eta = np.log(NTOT * HBARC ** 3 / 2 * (2 * np.pi / (M * T)) ** 1.5)
    for mu in (-.5, .5):
        for e in (5., 10., 20., 40.):
            om = np.linspace(-0.9 * e, 0.9 * e, 4001) + 1e-7
            q = np.sqrt(om ** 2 + 2 * e * (e - om) * (1 - mu))
            Q2 = M / (2 * T) * (-om / q + q / (2 * M)) ** 2
            S2 = M * M * T / (np.pi * q * -np.expm1(-om / T)) * (np.log1p(np.exp(eta - Q2)) - np.log1p(np.exp(eta - Q2 - om / T)))
            S4 = NTOT * HBARC ** 3 * np.sqrt(2 * np.pi * M / T) / q * np.exp(-Q2)
            bad = max(bad, np.max(np.abs(S2 - S4)) / np.max(S4))
    check("A7 Eq. (2) against Eq. (4), fraction of the peak", bad, 0.01)

    # A8, A9, A10: edge fluxes
    with open(here + "/reference/flux.dat", "w") as o:
        o.write("# T T_nu(or -eps0) grid(1: 60 bins, 2: log12, 3: GR1D) edge[MeV] exact flux[MeV^3/s]\n")
        for T, Tn in ((1., 5.5), (3., 3.5)):
            for ig, b in ((1, np.linspace(0, 60, 61)), (2, grid_log12()[0]), (3, grid_gr1d()[0])):
                for e, F in zip(b[1:-1], exact_flux(fd(Tn), T, b[1:-1])):
                    o.write("%.1f %.1f %d %.12e %.10e\n" % (T, Tn, ig, e, F))
        # consistency of the two exact integrals
        e, w = nodes(60, 0., 150.)
        Q = 4 * np.pi / (2 * np.pi * HBARC) ** 3 * np.sum(w * exact_flux(fd(5.5), 1., e)) 
        check("integral of the exact flux is the exact heating", Q / exact[2] - 1, 1e-3)

    # A12: residual of the correction when m grows
    for ic, lo, hi in ((0, 3.8, 4.3), (1, 14, 18), (2, 12, 17)):
        r = []
        for fac in (1, 4, 16):
            b, c = grid_fine(5.5, 16000)
            r.append(scheme_heating(fd(5.5), 3., b, c, ic, m=M * fac) / heating(fd(5.5), 3., 45 * 5.5, m=M * fac, n=(140, 24, 96)) - 1)
        ratio = np.array([r[0] / r[1], r[1] / r[2]])
        print("     A12 icorr %d: residuals" % ic, r, "ratios", ratio)
        check("A12 icorr %d ratio in %.1f-%.1f" % (ic, lo, hi), (ratio - (lo + hi) / 2) / ((hi - lo) / 2), 1)

    # A13: anisotropic blocking term against b of Part 1, for each nucleon species alone
    global NN
    save, big = NN, M * 256
    for i, nm in ((0, "n"), (1, "p")):
        NN = np.where(np.arange(2) == i, NTOT, 0.)
        dl = (V2[i] - A2) / (V2[i] + 3 * A2)
        for h, k in ((0.5, 0.), (0.9, 0.7)):
            f = fd(5.5)
            q0, qi, qa = [heating(f, 3., 45 * 5.5, m=big, blocking=bl, h=hh, k=kk, n=(140, 24, 96))
                          for bl, hh, kk in ((0, 0, 0), (1, 0, 0), (1, h, k))]
            b = 1 - 3 * (1 - dl) / (3 - dl) * h * h - 2 * dl / (3 - dl) * k * k
            check("A13 b of the plan, %s h=%.1f k=%.1f" % (nm, h, k), (qa - q0) / (qi - q0) - b, 1e-4)
    NN = save


if __name__ == "__main__":
    main()
    raise SystemExit(1 if FAIL else 0)
