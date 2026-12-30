#!/usr/bin/env python3
"""Rotating sphere of sphere_setup.h, exact for slow rotation: transfer equation along straight rays in the lab frame, expanded in the speed.
Angular momentum loss to first order, number and energy to second order. No closure, no moments, no random numbers.
exact_sphere.py OUT [N ...]    default grids 200 400 800, extrapolated. Writes OUT.json and OUT_tables.npz (largest N). Use a compute node.
Environment: EXPONENTS, those of the opacity, default "0 2". STAR: profile of profile_from_dump.py --flat --nov, computed instead of the sphere,
up to 150 km, nue or STAR_SPECIES, its own Omega = law 9 (changes: second order for the true speed).

f(r,n,e) = occupation, unchanged by boosts. l = r sin(theta) n_phi is constant along a ray, D = Gamma (1 - Omega l) the Doppler factor.
In the gas frame: opacity k(r,e) = ka + ks, emissivity q = ka fB + ks J', isotropic scattering. In the lab frame
   df/ds = D q(D e) - D k(D e) f,   D k(D e) = D^(1+L) k,   J'(e) = <D^-2 f(e/D)>.
Averages over all orientations of the star: <l^2> = p^2/3 (p: distance of the ray from the centre), <(r sin(theta))^2> = 2 r^2/3.
L = d/dln(e). f = f0 + l K + f2. K: first order, f2: second order, averaged.
Moments of the observer who rotates with the gas (tables, up to r = 80): int D^-(2+m) mu^m f(e/D), D^-a f(e/D) = exp(-(a+L) ln D) f.
check: do these moments satisfy the equations of moments that M1 solves (energy, momentum, angular momentum)?"""
import json, os, sys
from multiprocessing import Pool
import numpy as np

R, TB, E0, NG = 36., 5., 15., 12
XG, WG = np.polynomial.legendre.leggauss(NG); XG = .5 * (XG + 1); WG = .5 * WG
LNE = np.linspace(np.log(.25), np.log(170.), 112); EN = np.exp(LNE); DL = LNE[1] - LNE[0]; FB = 1 / (np.exp(EN / TB) + 1) / 1e4
OM = {1: lambda r: 1.18 / 30 * np.exp(-(r / 36) ** 6 - (r / 45) ** 8), 2: lambda r: .25 / (1 + r * r / 64) * np.exp(-(r / 45) ** 8),
      3: lambda r: (.15 + np.exp(-((r - 18) / 5) ** 2)) * np.exp(-(r / 45) ** 8) / 18 / 1.15, 4: lambda r: np.ones_like(r) / R}
KAP = {"sphere": lambda r: (.15 / (1 + (r / 12) ** 12), .5 / (1 + (r / 25) ** 12)), "opaque": lambda r: (np.ones_like(r), 0 * r)}


class Star:                                   # opacities log-log in energy, linear in r between the zone centres in the logarithm, as mc_star.c
    def __init__(s, file, sp=0):
        L = open(file).read().split("\n"); nz, ng, ns = map(int, L[0].split()); s.e, s.lo, s.hi = (np.array(x.split(), float) for x in L[1:4]); Z = np.array([x.split() for x in L[4:4 + nz]], float); s.rc = Z[:, 2]; s.T = Z[:, 7]; s.eta = Z[:, 10 + sp]; s.om = Z[:, 6] / Z[:, 2]
        a = 10 + ns; s.k = [np.log(np.maximum(Z[:, a + (m * ns + sp) * ng:][:, :ng], 1e-30)) for m in (0, 1)]; assert abs(Z[:, 5]).max() == 0 and abs(Z[:, 3:5] - 1).max() == 0
    def __call__(s, r):                       # ka, ks, fB at (r, e)
        x = np.interp(LNE, np.log(s.e), np.arange(len(s.e))); i = np.minimum(x.astype(int), len(s.e) - 2); f = x - i; o = []
        for k in s.k: q = (1 - f) * k[:, i] + f * k[:, i + 1]; o.append(np.exp(np.array([np.interp(r, s.rc, a) for a in q.T]).T))
        T, eta = (np.interp(r, s.rc, a)[:, None] for a in (s.T, s.eta)); return o[0], o[1], 1 / (np.exp(np.minimum(EN / T - eta, 600)) + 1) / 1e4


def dln(a):                                   # d/dln(e) along the last axis, 9 points, 0 outside
    c = (4 / 5, -1 / 5, 4 / 105, -1 / 280); b = np.pad(a, [(0, 0)] * (a.ndim - 1) + [(4, 4)], mode="edge"); n = a.shape[-1]
    return sum(c[j - 1] * (b[..., 4 + j:4 + j + n] - b[..., 4 - j:4 - j + n]) for j in (1, 2, 3, 4)) / DL


def parabola_weights(x):                      # integral over ascending x, mean of the two parabolas of every interval
    n = len(x); w = np.zeros(n); a, b = x[:-1], x[1:]; m = .5 * (a + b); h = b - a
    def add(j, i0):                           # intervals j, parabola through i0, i0+1, i0+2, Simpson is exact for it
        t = [x[i0], x[i0 + 1], x[i0 + 2]]
        for q in range(3):
            o = [t[s] for s in range(3) if s != q]; y = [np.where(i0 + q == j, 1., 0.), (m[j] - o[0]) * (m[j] - o[1]) / ((t[q] - o[0]) * (t[q] - o[1])), np.where(i0 + q == j + 1, 1., 0.)]
            np.add.at(w, i0 + q, c[j] * h[j] / 6 * (y[0] + 4 * y[1] + y[2]))
    c = np.full(n - 1, .5); c[0] = 1.; c[-1] = 1.
    add(np.arange(1, n - 1), np.arange(0, n - 2)); add(np.arange(0, n - 2), np.arange(0, n - 2)); return w


class Rays:
    """rays p = 0 ... R through the nodes r; w: weights of the mean over angle"""
    def __init__(s, N, R, Rmax):
        s.N = N; s.R = R; s.r = r = np.linspace(0, R, N + 1)[1:]
        s.p = p = np.concatenate([np.linspace(0, 1, 8)[:-1] * r[0], r]); s.P = len(p); s.z = np.sqrt(np.maximum(r[None] ** 2 - p[:, None] ** 2, 0))
        s.ok = r[None] >= p[:, None] - 1e-12; s.first = np.argmax(s.ok, 1); s.core = p < r[0] - 1e-12; s.w = np.zeros((s.P, N)); s.mu = np.where(s.ok, s.z / r[None], 0)
        for i in range(N):
            m = s.mu[:i + 8, i]; x = np.concatenate([-m, m[::-1][1:]]); q = parabola_weights(x); n = len(m); v = q[:n].copy(); v[-1] *= .5; s.w[:n, i] = v
        s.re = np.concatenate([r, R + (Rmax - R) * np.linspace(0, 1, max(20, N // 4) + 1)[1:]]); s.we = np.zeros((s.P, len(s.re) - N)); s.me = np.sqrt(1 - (p[:, None] / s.re[None, N:]) ** 2)   # outside: free
        for i in range(len(s.re) - N): s.we[:, i] = parabola_weights(s.me[::-1, i])[::-1]

    def cells(s, k):                          # opacity k(r) and source and source linear in z^2 inside a cell: transmission, weights inwards (a) and outwards (b)
        z0, z1 = s.z[:, :-1], s.z[:, 1:]; ok = s.ok[:, :-1]; d = np.where(ok, z1 - z0, 0); den = np.where(ok, z1 ** 2 - z0 ** 2, 1); k0, k1 = k[:-1], k[1:]
        t = lambda z: k0 * (z - z0) + (k1 - k0) * ((z ** 3 - z0 ** 3) / 3 - z0 ** 2 * (z - z0)) / den     # optical depth from z0
        T = np.where(ok, t(z1), 0); a0, a1, b0, b1 = (np.zeros_like(T) for _ in range(4))
        for x, w in zip(XG, WG):
            z = z0 + x * d; y = (z ** 2 - z0 ** 2) / den; kk = (k0 + (k1 - k0) * y) * w * d; tz = t(z); ei = np.exp(-np.maximum(tz, 0)) * kk; eo = np.exp(-np.maximum(T - tz, 0)) * kk
            a0 += ei * (1 - y); a1 += ei * y; b0 += eo * (1 - y); b1 += eo * y
        for u in (a0, a1, b0, b1): u[~ok] = 0
        n = (1 - np.exp(-T)); f = np.where(n > 1e-9, n / np.maximum(a0 + a1, 1e-300), 1); a0 *= f; a1 *= f; f = np.where(n > 1e-9, n / np.maximum(b0 + b1, 1e-300), 1); b0 *= f; b1 *= f    # constant source exact
        return np.exp(-T), a0, a1, b0, b1, np.exp(-2 * k[0] * np.where(s.core, s.z[:, 0], 0))

    def march(s, c, Sm, Sp):                  # intensities inwards and outwards for source functions (P,N)
        e, a0, a1, b0, b1, ec = c; N = s.N; Im = np.zeros((s.P, N)); Ip = np.zeros((s.P, N)); A = np.arange(s.P)
        for i in range(N - 2, -1, -1): Im[:, i] = np.where(s.ok[:, i], Im[:, i + 1] * e[:, i] + Sm[:, i + 1] * a1[:, i] + Sm[:, i] * a0[:, i], 0)
        st = Im[A, s.first]; st = np.where(s.core, st * ec + Sp[:, 0] * (1 - ec), st); Ip[A, s.first] = st
        for i in range(N - 1): Ip[:, i + 1] = np.where(s.ok[:, i], Ip[:, i] * e[:, i] + Sp[:, i] * b0[:, i] + Sp[:, i + 1] * b1[:, i], Ip[:, i + 1])
        return Im, Ip

    def Lam(s, c):                            # mean intensity = Lam . source function
        e, a0, a1, b0, b1, ec = c; N = s.N; I = np.zeros((s.P, N)); M = np.zeros((N, N)); T = np.zeros((s.P, N)); byf = [np.where(s.first == i)[0] for i in range(N)]
        T[byf[N - 1]] = 0
        for i in range(N - 2, -1, -1):
            I *= e[:, i, None]; I[:, i + 1] += a1[:, i]; I[:, i] += a0[:, i]; M[i] += .5 * s.w[:, i] @ I; T[byf[i]] = I[byf[i]]
        T[s.core] *= ec[s.core, None]; T[s.core, 0] += 1 - ec[s.core]; I[:] = 0; I[byf[0]] = T[byf[0]]; M[0] += .5 * s.w[:, 0] @ I
        for i in range(N - 1):
            I *= e[:, i, None]; I[:, i] += b0[:, i]; I[:, i + 1] += b1[:, i]; I[byf[i + 1]] = T[byf[i + 1]]; M[i + 1] += .5 * s.w[:, i + 1] @ I
        return M

    def avg(s, Im, Ip, x=1., odd=False): return .5 * ((x * ((Ip - Im) if odd else (Ip + Im))) * s.w).sum(0)
    def mom(s, Im, Ip, n):                    # <mu^m f>, m = 0 ... n-1, inside and outside
        return np.array([np.concatenate([s.avg(Im, Ip, s.mu ** m, m % 2 == 1), .5 * (s.we * s.me ** m * Ip[:, -1:]).sum(0)]) for m in range(n)])
    def out(s, Ip, x=1.): return 8 * np.pi ** 2 * s.R ** 2 * (s.w[:, -1] * s.mu[:, -1] * x * Ip[:, -1]).sum()     # flux through R, x: function of p


G = {}
def stage1(j):                                # f0
    y = G["y"]; ka, ks, fB = (G[n][:, j] for n in ("ka", "ks", "fB")); k = ka + ks; c = y.cells(k); M = y.Lam(c); al = ks / k
    J = np.linalg.solve(np.eye(y.N) - M * al[None], M @ (ka / k * fB)); S = np.broadcast_to(((ka * fB + ks * J) / k)[None], (y.P, y.N)); Im, Ip = y.march(c, S, S)
    return J, y.avg(Im, Ip, y.p[:, None] ** 2 / 3), M, y.out(Ip), y.mom(Im, Ip, 5)


def first(j, O):                              # K for one rotation law, and what stage3 needs
    y = G["y"]; k = G["k"][:, j]; c = y.cells(k); S = np.broadcast_to((G["Q"][:, j] / k)[None], (y.P, y.N)); Fm, Fp = y.march(c, S, S)
    q1 = -O * G["Q1"][:, j] / k; a = O * G["k1"][:, j] / k; return y, k, c, Fm, Fp, *y.march(c, q1 + a * Fm, q1 + a * Fp)


def stage2(j):                                # K for every rotation law, speed 1
    o = []
    for l in G["laws"]: y, k, c, Fm, Fp, Km, Kp = first(j, OM[l](G["y"].r)); o.append((y.avg(Km, Kp, y.p[:, None] ** 2 / 3), y.out(Kp, y.p ** 2 / 3), y.mom(Km, Kp, 5)))
    return o


def stage3(j):                                # f2, averaged over all orientations
    o = []
    for n, l in enumerate(G["laws"]):
        O = OM[l](G["y"].r); y, k, c, Fm, Fp, Km, Kp = first(j, O); p2 = y.p[:, None] ** 2 / 3; r2 = y.r ** 2 / 3; al = G["ks"][:, j] / k; Q1, Q2, k1, k2 = (G[x][:, j] for x in ("Q1", "Q2", "k1", "k2"))
        s = lambda F, K: O ** 2 * ((Q1 * r2 + .5 * Q2 * p2) - F * (k1 * r2 + .5 * k2 * p2)) / k + al * G["X2"][n][:, j] + O * k1 / k * p2 * K
        A, B = s(Fm, Km), s(Fp, Kp); Im, Ip = y.march(c, A, B); J2 = np.linalg.solve(np.eye(y.N) - G["M"][j] * al[None], y.avg(Im, Ip)); Im, Ip = y.march(c, A + al * J2, B + al * J2); o.append((y.out(Ip), y.mom(Im, Ip, 3)))
    return o


def exact(N, kind="sphere", ex=0, tau=1., laws=(1, 2, 3), procs=None, star=None, Rs=R, Rmax=80.):
    """number, energy without rotation; per law: J/speed, relative change of energy and number / speed^2; tables of the moments"""
    y = Rays(N, Rs, Rmax); g = (EN / E0) ** ex; ka, ks, fB = star(y.r) if star else (*(tau * a[:, None] * g for a in KAP[kind](y.r)), np.broadcast_to(FB, (N, len(EN)))); k = ka + ks; up = lambda f, a: a * f + dln(f)
    G.clear(); G.update(y=y, laws=laws, ka=ka, ks=ks, fB=fB, k=k, k1=up(k, 1), k2=up(dln(k), 1)); procs = procs or int(os.environ.get("SLURM_CPUS_PER_TASK", 2)); js = range(len(EN)); nu = lambda a, n: (a * EN ** (n + 1)).sum(-1) * DL
    if not star: G["k1"], G["k2"] = (1 + ex) * k, (1 + ex) * ex * k          # exact at the ends of the energy grid
    def pmap(f):
        with Pool(procs) as q: return q.map(f, js, chunksize=1)
    a = pmap(stage1); J0, m2 = (np.array([b[i] for b in a]).T for i in (0, 1)); G["M"] = [b[2] for b in a]; L0 = np.array([b[3] for b in a]); m0 = np.array([b[4] for b in a]).transpose(1, 2, 0)      # (m, r, e)
    G["Q"] = Q = ka * fB + ks * J0; G["Q1"] = up(Q, 1); G["Q2"] = up(dln(Q), 1); b = pmap(stage2); G["X2"] = []; res = dict(number=nu(L0, 2), energy=nu(L0, 3), laws={})
    tab = dict(r=y.re, e=EN, J0=m0[0], H0=m0[1], K0=m0[2], N0=m0[3], ka=ka, ks=ks, fB=fB); rr = y.re[:, None]; mK = []; r2 = y.r[:, None] ** 2 / 3
    for n, l in enumerate(laws):
        O = OM[l](y.r)[:, None]; k2 = np.array([c[n][0] for c in b]).T; G["X2"].append(O ** 2 * (.5 * up(up(m2, 2), 3) - r2 * up(J0, 2)) + O * up(k2, 2))
        # moments seen by the rotating observer (4 pi left out): Fphi, Prphi, Qrrphi, amplitude at the equator, speed 1, per energy
        m1 = np.array([c[n][2] for c in b]).transpose(1, 2, 0); mK.append(m1); v = OM[l](y.re)[:, None] * rr; pt, ht, qt = (.5 * (m0[i] - m0[i + 2]) for i in (0, 1, 2))
        tab["Fphi%d" % l] = v * (up(pt, 3) - m0[0]) + rr * .5 * (m1[0] - m1[2]); tab["Prphi%d" % l] = v * (up(ht, 4) - m0[1]) + rr * .5 * (m1[1] - m1[3]); tab["Qrrphi%d" % l] = v * (up(qt, 5) - m0[2]) + rr * .5 * (m1[2] - m1[4])
        res["laws"][l] = dict(J=nu(np.array([c[n][1] for c in b]), 3))
    d = pmap(stage3)
    for n, l in enumerate(laws): f2 = np.array([c[n][0] for c in d]); res["laws"][l].update(energy=nu(f2, 3) / res["energy"], number=nu(f2, 2) / res["number"])
    for n, l in enumerate(laws):                # change of J, H, K for speed 1
        m2 = np.array([c[n][1] for c in d]).transpose(1, 2, 0); O = OM[l](y.re)[:, None]
        for m, name in enumerate("JHK"):
            a = 2 + m; q0 = rr ** 2 / 3 * (m0[m] - m0[m + 2]); q1 = rr ** 2 / 3 * (mK[n][m] - mK[n][m + 2]); tab["%s2_%d" % (name, l)] = m2[m] + O * up(q1, a) + O ** 2 * (.5 * up(up(q0, a), a + 1) - rr ** 2 / 3 * up(m0[m], a))
    for l in laws: res["laws"][l]["mean"] = res["laws"][l]["energy"] - res["laws"][l]["number"]
    return res, tab


def check(t, laws=(1, 2, 3)):
    """residual of the equations of moments, relative to the largest term, energies weighted as in the energy flux; r = 1 ... R - 1"""
    r = t["r"]; e = t["e"]; n = len(t["ka"]); d = lambda a: np.gradient(a, t["r"], axis=0, edge_order=2); ka, k, fB = (np.pad(x, ((0, len(r) - n), (0, 0))) for x in (t["ka"], t["ka"] + t["ks"], t["fB"])); R = r[n - 1]; r = r[:, None]; o = {}
    def res(*a):                                # sum of a = 0 ?
        a = [np.broadcast_to(x, t["J0"].shape)[(r[:, 0] > 1) & (r[:, 0] < R - 1)] for x in a]; w = e ** 3 * DL * e; z = np.abs(sum(a)) @ w; return (z / max(np.abs(x @ w).max() for x in a)).max()
    J, H, K, N = (t[x] for x in ("J0", "H0", "K0", "N0")); pt = .5 * (J - K); ht = .5 * (H - N); o["energy0"] = res(d(r ** 2 * H) / r ** 2, -ka * fB, ka * J); o["momentum0"] = res(d(K), (3 * K - J) / r, k * H)
    for l in laws:
        O = OM[l](r); rO = r * d(O); v = O * r; Fp, Pp, Q = (t["%s%d" % (x, l)] for x in ("Fphi", "Prphi", "Qrrphi")); J2, H2, K2 = (t["%s2_%d" % (x, l)] for x in "JHK")
        w = lambda f, a: a * f + dln(f)
        o["angmom%d" % l] = res(d(r ** 3 * Pp) / r ** 3, H * d(r ** 2 * O) / r, k * Fp, -w(rO * ht, 4))
        o["energy%d" % l] = res(d(r ** 2 * H2) / r ** 2, ka * J2, -w(2 / 3 * (rO * Pp - O ** 2 * r * H), 3))
        o["momentum%d" % l] = res(d(K2), (3 * K2 - J2) / r, k * H2, -2 / 3 * (2 * v * Fp + v ** 2 * (J + pt)) / r, -w(2 / 3 * (rO * Q - O ** 2 * r * K), 4))
    return o


def flat(r): return np.array([r["number"], r["energy"]] + [r["laws"][l][k] for l in r["laws"] for k in ("J", "energy", "mean")])


if __name__ == "__main__":
    out = sys.argv[1]; grids = [int(a) for a in sys.argv[2:]] or [200, 400, 800]; D = {}; T = {}
    if "STAR" in os.environ:
        st = Star(os.environ["STAR"], int(os.environ.get("STAR_SPECIES", 0))); OM[9] = lambda r: np.interp(r, st.rc, st.om); a = []
        for n in grids: x, t = exact(n, laws=(9,), star=st, Rs=150., Rmax=300.); a.append(flat(x)); print("star N %d: number, energy, J, change of energy, mean" % n, " ".join("%.6g" % v for v in a[-1]), "| residuals", " ".join("%s %.1e" % q for q in check(t, (9,)).items()), flush=True)
        x = a[-1] + (a[-1] - a[-2]) / 3; print("   extrapolated", " ".join("%.6g" % v for v in x)); json.dump({"9_1": dict(value=x.tolist(), last=a[-1].tolist())}, open(out + ".json", "w")); np.savez_compressed(out + "_tables.npz", **{"9_1_" + k: v for k, v in t.items()}, Omega9=OM[9](t["r"])); sys.exit()
    # closed forms: opaque sphere, rigid: energy +b^2/3, number 0, J = 2/3 b R L. Transparent sphere, rigid: energy + b^2 <r^2>/(3 R^2)
    for name, ex, tau, want in (("opaque", 0, 30., "energy 1/3, number 0, J/(R L) 2/3, up to about 1/(opacity R) = 1e-3"), ("opaque", 0, 1e-5, "energy <r^2>/(3 R^2) = 1/5, number 0")):
        a, _ = exact(grids[0], name, ex, tau, laws=(4,)); q = a["laws"][4]; print("closed form %s x %g: energy %.5f number %.5f J/(R L) %.5f   expected %s" % (name, tau, q["energy"], q["number"], q["J"] / R / a["energy"], want), flush=True)
    for ex in [int(a) for a in os.environ.get("EXPONENTS", "0 2").split()]:
        for tau in 1., .25, 4.:
            a = []
            for n in grids:
                x, t = exact(n, ex=ex, tau=tau); a.append(flat(x)); print("opacity ~ e^%d x %g N %d:" % (ex, tau, n), " ".join("%.6g" % v for v in a[-1]), flush=True)
            o = np.log2(np.abs((a[-2] - a[-3]) / (a[-1] - a[-2]))) if len(a) > 2 else np.full(len(a[0]), 2.); x = a[-1] + (a[-1] - a[-2]) / 3
            D["%d_%g" % (ex, tau)] = dict(value=x.tolist(), last=a[-1].tolist(), order=o.tolist()); T.update({"%d_%g_%s" % (ex, tau, k): v for k, v in t.items()}); print("   extrapolated", " ".join("%.6g" % v for v in x), "| order", " ".join("%.1f" % v for v in o), flush=True); print("   residuals", " ".join("%s %.1e" % q for q in check(t).items()), flush=True)
    json.dump(D, open(out + ".json", "w"), indent=0); np.savez_compressed(out + "_tables.npz", **T)
