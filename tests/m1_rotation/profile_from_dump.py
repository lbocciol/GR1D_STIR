#!/usr/bin/env python3
"""Frozen star for mc_star.c and test_sphere.F90 (LAW 9), from a GR1D restart file:
profile_from_dump.py DUMP OUT [--zones F] [--groups N] [--rout KM] [--flat] [--norot] [--nov]
F: every zone is split into F, values linear in r between the zone centres (opacities in the logarithm). N: number of energy groups over
the same range; opacities log-log between the group centres of the dump, as in mc_star. --flat: no gravity. --norot, --nov: no vphi, no v.
Units: km, MeV, c = 1. Opacities 1/km. The emission is opacity x e^3/(exp(e/T-eta)+1)/1e4 per steradian, eta from the emissivity of the dump.
Lines: nz ng ns / group centres / bottoms / tops / per zone: r_lo r_hi r alpha X v vphi T p0 dln(alpha)/dr eta(ns) ka(ns,ng) ks(ns,ng) E(ns,ng) F(ns,ng)
p0 = d(mass)/dr/(4 pi r^2). E and F of the dump are only the start values of M1."""
import argparse
import h5py, numpy as np
from scipy.interpolate import PchipInterpolator
a = argparse.ArgumentParser(); a.add_argument("dump"); a.add_argument("out"); a.add_argument("--zones", type=int, default=1); a.add_argument("--groups", type=int, default=0)
a.add_argument("--rout", type=float, default=320.); [a.add_argument("--" + n, action="store_true") for n in ("flat", "norot", "nov")]; a = a.parse_args()
KM = 6.77140812e-6 * 1e5; MEV = 1.60217733e-6 * 5.59424238e-55; G = 4
with h5py.File(a.dump, "r") as f:
    g = lambda k: f[k][()][..., G:-G]
    r = g("x1") / KM; n = int(np.searchsorted(r, a.rout)); D = {k: g(k)[:n] for k in ("alp", "X", "v", "vphi", "temperature", "rho", "eps", "press", "W")}; r = r[:n]
    e = f["nulibtable_energies"][()] / MEV; w = f["nulibtable_ewidths"][()]; eas = g("eas")[..., :n]; Q = g("q_M1")[..., :n]
ng, ns = len(e), eas.shape[2]; bot = np.concatenate([[0], np.cumsum(w)[:-1]]); top = np.cumsum(w)
assert abs((bot + top) / 2 / e - 1).max() < 1e-3
ri = [0.]
for x in r: ri.append(2 * x - ri[-1])
ri = np.array(ri); T = D["temperature"]
ka = eas[1].transpose(1, 0, 2) * KM; ks = eas[2].transpose(1, 0, 2) * KM                 # species, group, zone
# degeneracy from emissivity / absorption = 1/(h c)^3 e^3 f de c in code units, at the group with f closest to 0.1; the other groups check it
LEN = 6.77140812e-6; conv = (2 * np.pi * 1.97326966e-11) ** 3 / (2.99792458e10 * (5.59424238e-55 / (LEN ** 3 * 2.03001708e5)) * LEN * w * 1.60217733e-6 * e ** 3)
eta = np.zeros((ns, n)); bad = 0
for s in range(ns):
    fq = np.clip(eas[0, :, s] / np.maximum(eas[1, :, s], 1e-300) * conv[:, None] / (4 if s == 2 and ns == 3 else 1), 1e-300, 1 - 1e-15)
    j = np.argmin(np.abs(np.log(fq / .1)), 0); q = fq[j, np.arange(n)]; eta[s] = np.log(q / (1 - q)) + e[j] / T
    fd = 1 / (np.exp(np.minimum(e[:, None] / T - eta[s], 600)) + 1); m = (fd > 1e-6) & (r < 100)
    bad = max(bad, np.abs(np.log(fq / fd))[m].max())
    if s == 2: assert np.abs(eta[2][r < 100]).max() < 1e-2, np.abs(eta[2][r < 100]).max(); eta[2] = 0
rho, eps, p, W = D["rho"], D["eps"], D["press"], D["W"]; p0 = ((rho * (1 + eps) + p) * W ** 2 - p) * KM ** -2
if a.flat: D["alp"] = np.ones(n); D["X"] = np.ones(n); p0 = 0 * p0
if a.norot: D["vphi"] = np.zeros(n)
if a.nov: D["v"] = np.zeros(n)
# finer zones
Fz = a.zones; rn = np.concatenate([ri[i] + (ri[i + 1] - ri[i]) * np.arange(Fz) / Fz for i in range(n)] + [[ri[-1]]]); rc = (rn[1:] + rn[:-1]) / 2
odd = {"v", "vphi"}
def L(y, o=False):                       # linear between centres, vphi and v through 0 at r = 0, others flat inside the first centre
    return np.interp(rc, np.concatenate([[0], r]), np.concatenate([[0 if o else y[0]], y])) if Fz > 1 else y
la = L(np.log(D["alp"])); V = [np.exp(la), L(D["X"]), L(D["v"], True), L(D["vphi"], True), L(T), L(p0)]
dp = np.interp(rc, (r[1:] + r[:-1]) / 2, np.diff(np.log(D["alp"])) / np.diff(r)) * np.minimum(1, rc / r[1]); V.append(dp)
lk = [np.array([[L(np.log(np.maximum(k[s, j], 1e-40))) for j in range(ng)] for s in range(ns)]) for k in (ka, ks)]; et = np.array([L(eta[s]) for s in range(ns)])
lE = np.array([[L(np.log(np.maximum(Q[0][j, s] / w[j], 1e-60))) for j in range(ng)] for s in range(ns)]); hF = np.array([[L(Q[1][j, s] / D["X"] / Q[0][j, s]) for j in range(ng)] for s in range(ns)])
# other groups
N = a.groups or ng
if N != ng:
    edge = PchipInterpolator(np.arange(1, ng + 1), np.log(top)); sN = np.arange(N + 1) * ng / N
    b = np.where(sN >= 1, np.exp(edge(np.maximum(sN, 1))), top[0] * sN); bot, top = b[:-1], b[1:]
en = (bot + top) / 2; wn = top - bot
def G_(y):                               # log-log in energy, straight on at the ends
    x, xn = np.log(e), np.log(en); i = np.clip(np.searchsorted(x, xn) - 1, 0, ng - 2); q = ((xn - x[i]) / (x[i + 1] - x[i]))[None, :, None]; return y[:, i] * (1 - q) + y[:, i + 1] * q
if N != ng: lk = [G_(y) for y in lk]; lE = G_(lE); hF = np.clip(G_(hF), -.99, .99)
E = np.exp(lE) * wn[None, :, None]; const = MEV and E.max() ; F = hF * E
# scale of the start values: equilibrium where it is opaque
k0 = 2; eq = (en ** 3 / (np.exp(np.minimum(en / V[4][k0] - et[2 if ns > 2 else 0][k0], 600)) + 1) / 1e4 * wn).sum(); sc = eq / E[2 if ns > 2 else 0][:, k0].sum(); E *= sc; F *= sc
with open(a.out, "w") as o:
    o.write("%d %d %d\n" % (len(rc), N, ns)); [o.write(" ".join("%.10e" % x for x in y) + "\n") for y in (en, bot, top)]
    for i in range(len(rc)):
        o.write(" ".join("%.9e" % x for x in [rn[i], rn[i + 1], rc[i], *(y[i] for y in V), *et[:, i], *np.exp(lk[0][:, :, i]).ravel(), *np.exp(lk[1][:, :, i]).ravel(), *E[:, :, i].ravel(), *F[:, :, i].ravel()]) + "\n")
print("%s: %d zones to %.1f km, %d groups, largest vphi %.3f, equilibrium spectrum: largest |ln(f/f_FD)| %.1e" % (a.out, len(rc), rn[-1], N, V[3].max(), bad))
