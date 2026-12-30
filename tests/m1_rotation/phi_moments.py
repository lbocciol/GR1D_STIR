#!/usr/bin/env python3
"""Candidates for the angular momentum in M1, on paper only, against exact_sphere.py (slow rotation, first order).
f = f0 + l K, l = r sin(theta) n_phi constant along a ray, so K obeys the transfer equation of a scalar. With a_m = <mu^m (1-mu^2) K>:
   (r^4 a1)'/r^4         = Omega [(1+L) k <(1-mu^2) f0> - 2/3 (1+L) Q] - k a0
   a2' + (5 a2 - a0)/r   = Omega (1+L) k <mu (1-mu^2) f0>              - k a1
Closed by a2 = chi_phi a0. Moments of the rotating observer (Fphi, Prphi, Qrrphi) from a0, a1, a2 as in exact_sphere.py.
now   GR1D: Prphi = s Fphi - (4+s)/15 E lambda r dOmega/dr (1-2F/E), one Fphi/E for all groups
each  as now, but an equation of angular momentum for every group (with the shift between groups) instead of one for the sum
two   two equations, chi_phi(F/E) of the maximum entropy distribution exp(b mu), per energy
twoM  the same, and the third moment of f0 from the M1 closure as well
own   as two, chi_phi from a1/a0 with the same maximum entropy distribution, nonlinear (iterated)
phi_moments.py EXACT...     prefixes of the files of exact_sphere.py; writes the tables for closure_or_angmom.py to EXACT_T.npz"""
import os, sys
from multiprocessing import Pool
import numpy as np
from scipy.linalg import solve_banded
from exact_sphere import OM, EN, DL, dln

b = np.concatenate([[1e-4], np.geomspace(1e-3, 2000, 4000)]); mu = (np.arange(4000) + .5) / 2000 - 1            # maximum entropy closure as functions of h = F/E
u, wu = np.polynomial.legendre.leggauss(64); u = .5 * (u + 1); wu = .5 * wu; CH = []; HT = []; CP = []; HP = []; NN = []
for B in b:                                  # mu = 1 - s, weight exp(-B s), s from 0 to min(2, 60/B)
    S = min(2., 60 / B); m = 1 - S * u; w = wu * np.exp(-B * S * u); n = w.sum(); q = (w * (1 - m * m)).sum()
    HT.append((w * m).sum() / n); CH.append((w * m * m).sum() / n); NN.append((w * m ** 3).sum() / n); CP.append((w * m * m * (1 - m * m)).sum() / q); HP.append((w * m * (1 - m * m)).sum() / q)
HT, CH, CP, HP, NN = map(np.array, (HT, CH, CP, HP, NN)); fun = lambda F: lambda h: np.interp(np.abs(h), HT, F)
chiphi, hphi_free = fun(CP), fun(HP); ME = lambda h: 1 / 3 + 2 * h * h / 15 * (3 - h + 3 * h * h)


def two(r, k, S0, S1, c, hp):                 # one energy: a0, a1
    n = len(r); H = np.diff(r); m = np.zeros((7, 2 * n)); y = np.zeros(2 * n); A = lambda i, j, v: np.add.at(m, (3 + i - j, j), v); i = np.arange(n - 1); r4 = (r / r[-1]) ** 4
    A(np.array([0]), np.array([1]), 1.); A(np.array([0]), np.array([0]), r[0] / 5 * k[0]); y[0] = r[0] / 5 * S0[0]
    A(np.array([2 * n - 1]), np.array([2 * n - 1]), 1.); A(np.array([2 * n - 1]), np.array([2 * n - 2]), -hp[-1])
    s = r4[1:]                                # rows 2i+1: first equation over r^4, 2i+2: second
    A(2 * i + 1, 2 * i + 1, -r4[:-1] / s); A(2 * i + 1, 2 * i + 3, 1. + 0 * s); A(2 * i + 1, 2 * i, .5 * H * r4[:-1] / s * k[:-1]); A(2 * i + 1, 2 * i + 2, .5 * H * k[1:]); y[1:-1:2] = .5 * H * (S0[:-1] * r4[:-1] / s + S0[1:])
    A(2 * i + 2, 2 * i, -c[:-1] + .5 * H * (5 * c[:-1] - 1) / r[:-1]); A(2 * i + 2, 2 * i + 2, c[1:] + .5 * H * (5 * c[1:] - 1) / r[1:]); A(2 * i + 2, 2 * i + 1, .5 * H * k[:-1]); A(2 * i + 2, 2 * i + 3, .5 * H * k[1:]); y[2:-1:2] = .5 * H * (S1[:-1] + S1[1:])
    x = solve_banded((3, 3), m, y); return x[::2], x[1::2]


def now(t, k, O, dO, x, w):                   # as src/M1/M1_angmom.F90, with the exact E and F
    r = t["r"]; J, H = t["J0"], t["H0"]; h = H / J; c = ME(h); s = np.where(h > 1e-3, (3 * c - 1) / 2 / np.maximum(h, 1e-9), .6 * h); lam = 1 / (k + 1 / r[:, None]); sl = 4 + dln(np.log(lam)); V = sl.clip(0) / 15 * lam * np.maximum(0, 1 - 2 * h) * (r * dO)[:, None]    # over E
    E = J @ w; S = (s * J) @ w / E; Vs = (V * J) @ w / E; ka = (k * J) @ w / E; F = H @ w; y = np.zeros(len(r)); dq = np.gradient(r ** 2 * O, r); g = -ka / np.maximum(S, 1e-9); q = g * r ** 3 * Vs * E - r ** 2 * F * dq
    for i in range(1, len(r)):                # y = r^3 Prphi, implicit trapezoid with damping for the stiff centre
        d = r[i] - r[i - 1]; z = -.5 * d * (g[i] + g[i - 1])
        if z > .5: y[i] = (y[i - 1] + d * q[i]) / (1 - d * g[i])
        else: y[i] = (y[i - 1] * (1 + .5 * d * g[i - 1]) + .5 * d * (q[i] + q[i - 1])) / (1 - .5 * d * g[i])
    f = ((y / r ** 3 / E + Vs) / np.maximum(S, 1e-9))[:, None] * J; p = s * f - V * J; return f, p, p * h


def each(t, k, O, dO):                        # as now, per energy
    r = t["r"]; J, H, N = t["J0"], t["H0"], t["N0"]; h = H / J; c = ME(h); s = np.maximum(np.where(h > 1e-3, (3 * c - 1) / 2 / np.maximum(h, 1e-9), .6 * h), 1e-9); lam = 1 / (k + 1 / r[:, None]); R = r[:, None]
    V = (4 + dln(np.log(lam))).clip(0) / 15 * lam * np.maximum(0, 1 - 2 * h) * (r * dO)[:, None] * J; ht = .5 * (H - N); g = -k / s; q = g * R ** 3 * V - R ** 2 * H * np.gradient(r ** 2 * O, r)[:, None] + R ** 3 * (r * dO)[:, None] * (4 * ht + dln(ht)); y = np.zeros_like(J)
    for i in range(1, len(r)):
        d = r[i] - r[i - 1]; z = -.5 * d * (g[i] + g[i - 1]); a = (y[i - 1] + d * q[i]) / (1 - d * g[i]); b_ = (y[i - 1] * (1 + .5 * d * g[i - 1]) + .5 * d * (q[i] + q[i - 1])) / (1 - .5 * d * g[i]); y[i] = np.where(z > .5, a, b_)
    p = y / R ** 3; f = (p + V) / s; return f, p, p * h


def candidates(T, key, law):
    ex = int(key[0]); t = {k: T[key + "_" + k] for k in ("r", "J0", "H0", "K0", "N0")}; r = t["r"]; nin = len(T[key + "_ka"]); ka, ks, fB = (np.pad(T["%s_%s" % (key, n)], ((0, len(r) - nin), (0, 0))) for n in ("ka", "ks", "fB"))
    k = ka + ks; k1 = k + dln(k) if law == 9 else (1 + ex) * k; O = OM[law](r); dO = np.gradient(O, r); w = EN ** 4 * DL; J, H, K, N = (t[a] for a in ("J0", "H0", "K0", "N0")); Q = ka * fB + ks * J; h = H / J; R = r[:, None]; v = O[:, None] * R; out = {}
    def obs(a0, a1, a2, N): pt, ht = .5 * (J - K), .5 * (H - N); qt = .5 * (K - T4); return v * (3 * pt + dln(pt) - J) + R * .5 * a0, v * (4 * ht + dln(ht) - H) + R * .5 * a1, v * (5 * qt + dln(qt) - K) + R * .5 * a2
    fx, px, qx = (T["%s_%s%d" % (key, n, law)] for n in ("Fphi", "Prphi", "Qrrphi")); pt, ht = .5 * (J - K), .5 * (H - N)
    a0x = 2 / R * (fx - v * (3 * pt + dln(pt) - J)); a1x = 2 / R * (px - v * (4 * ht + dln(ht) - H))
    T4 = J * np.interp(h, HT, M4)             # fourth moment: maximum entropy (small term, only in Qrrphi)
    a2x = 2 / R * (qx - v * (5 * .5 * (K - T4) + dln(.5 * (K - T4)) - K))
    s1 = lambda third: O[:, None] * k1 * (H - third); S0 = O[:, None] * (k1 * (J - K) - 2 / 3 * (Q + dln(Q))); c3 = ME(h); NM = H * ((3 * c3 - 1) / 2 + .9 * (1 - c3))
    def run(c, third, kk=k): 
        z = [two(r, kk[:, j], S0[:, j], s1(third)[:, j], c[:, j], hphi_free(h[:, j])) for j in range(len(EN))]; return np.array([q[0] for q in z]).T, np.array([q[1] for q in z]).T
    out["exact"] = fx, px, qx; out["now"] = now(t, k, O, dO, ex, w); out["each"] = each(t, k, O, dO)
    a0, a1 = run(chiphi(h), N); out["two"] = obs(a0, a1, chiphi(h) * a0, N); a0, a1 = run(chiphi(h), NM); out["twoM"] = obs(a0, a1, chiphi(h) * a0, NM)
    c = chiphi(h); a0, a1 = run(c, N); d = 1.; it = 0
    while d > 1e-6 and it < 200:              # closure from a1/a0 instead of F/E. d: change of Prphi, energies weighted
        o1 = a1; c = .5 * (c + np.interp(np.abs(a1) / np.maximum(np.abs(a0), 1e-300), HP, CP)); a0, a1 = run(c, N); d = np.abs((a1 - o1) @ w * r ** 4).max() / np.abs(a1 @ w * r ** 4).max(); it += 1
    out["own"] = obs(a0, a1, c * a0, N); out["own_change"] = d, it
    return t, w, O, out, (a0x, a1x, a2x)


M4 = []
for B in b: S = min(2., 60 / B); m = 1 - S * u; w_ = wu * np.exp(-B * S * u); M4.append((w_ * m ** 4).sum() / w_.sum())
M4 = np.array(M4)
def Jloss(t, w, O, f, p, i): r = t["r"]; return 16 * np.pi ** 2 * r[i] ** 3 * 2 / 3 * ((O * r)[i] * (t["H0"][i] @ w) + p[i] @ w)


def report(T, key, laws=(1, 2, 3)):
    tab = {}
    for l in laws:
        t, w, O, out, _ = candidates(T, key, l); ch = out.pop("own_change"); i = len(T[key + "_ka"]) - 1; J = {n: Jloss(t, w, O, *o[:2], i) for n, o in out.items()}
        r = t["r"]; dO = np.gradient(O, r); a = 0
        if l == 9:                             # star: only outside effective optical depth 20 of all energies from 5 to 100 MeV
            ka, ks = T[key + "_ka"], T[key + "_ks"]; d = np.sqrt(3 * ka * (ka + ks)); d = (np.cumsum(d[::-1], 0)[::-1] * (r[1] - r[0]))[:, (EN > 5) & (EN < 100)].min(1); a = int(np.argmax(d < 20))
        gain = {n: np.trapz(((-(r ** 3 * dO)[:, None] * o[1] + (O ** 2 * r ** 3)[:, None] * t["H0"]) @ w)[a:i + 1], r[a:i + 1]) for n, o in out.items()}   # energy from the rotation
        e = lambda n: np.sqrt((((out[n][1] - out["exact"][1]) @ w * r ** 2)[a:i] ** 2).sum() / (((out["exact"][1] + (O * r)[:, None] * t["H0"]) @ w * r ** 2)[a:i] ** 2).sum())
        print("e^%s x %-4s law %d J exact %.6g " % (*key.split("_"), l, J["exact"]), "  ".join("%s %.3f, energy gained %.3f, Prphi off by %.3f;" % (n, J[n] / J["exact"], gain[n] / gain["exact"], e(n)) for n in out if n != "exact"), " own: last change %.0e after %d iterations" % ch, flush=True)
        for n, k in zip(("Fphi", "Prphi", "Qrrphi"), range(3)): tab.update({"%s_%s_%s%d" % (key, m, n, l): out[m][k] for m in ("now", "each", "two", "own")})
    return tab


if __name__ == "__main__":
    for E in sys.argv[1:]:
        T = np.load(E + "_tables.npz"); T = {k: T[k] for k in T.files}; O = {}
        star = "Omega9" in T; rr = T["9_1_r"] if star else 0; OM[9] = lambda r: np.interp(r, rr, T["Omega9"])
        with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 2))) as q:
            for d in q.starmap(report, [(T, key, (l,)) for key in sorted({"_".join(k.split("_")[:2]) for k in T} - {"Omega9"}) for l in ((9,) if star else (1, 2, 3))], chunksize=1): O.update(d)
        np.savez_compressed(E + "_T.npz", **O)
