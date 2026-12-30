#!/usr/bin/env python3
"""M1 in the lab frame for the rotating sphere of sphere_setup.h: the general equations of Shibata et al. 2011, integrated over energy
(their Eqs. 3.39, 3.40). They do not treat rotation; here u^phi is inserted. Closure in the gas frame as in GR1D, not their Eq. 6.3.
Evolved: E, F_r and F_phi of the lab observer. No rotating observer, no gamma factors by hand, no centrifugal or Doppler term: they must
come out by themselves. No code shared with GR1D.

   dE/dt     + 1/r^2 d(r^2 F_r)/dr      = S^t
   dF_r/dt   + 1/r^2 d(r^2 P_rr)/dr     = (P_thth + P_phph)/r + S^r
   dF_phi/dt + 1/r^3 d(r^3 P_rphi)/dr   = S^phi                              (angular momentum r sin(theta) F_phi)

S^a = (eta - ka J) u^a - (ka+ks) H^a, u = gam (1, 0, vphi), vphi = Omega(r) r sin(theta). J, H, K of the gas from E, F and the maximum
entropy closure in the gas frame. Each latitude is solved on its own (no flux along theta), then averaged over the sphere.
Constant opacity only (no energy groups needed).      shibata_lab.py LAW SPEED ZONES [OUT.npz [NTHETA]]
NTHETA = 0: only sin^2(theta) = 2/3, which is what 1.5D assumes.
shibata_lab.py LAW SPEED ZONES --rotating: the same problem in the frame that rotates with the gas, as in GR1D, against the lab frame."""
import sys
import numpy as np

KA, KS, TB, EMAX = 0.15, 0.5, 5.0, 200.0


def omega(law, sp, r):
    cut = np.exp(-(r / 45.0) ** 8)
    if law == 1: return sp / 30 * np.exp(-(r / 36) ** 6) * cut * 1.18
    if law == 2: return sp * 2 / 8 / (1 + r * r / 64) * cut
    return sp / 18 * (0.15 + np.exp(-((r - 18) / 5) ** 2)) * cut / 1.15


def opacity(r):
    ka = np.where(r < 36, KA / (1 + (r / 12) ** 12), 0); ks = np.where(r < 36, KS / (1 + (r / 25) ** 12), 0)
    return ka, ks, ka + ks


def blackbody():
    e = (np.arange(40000) + 0.5) * EMAX / 40000
    return np.sum(e ** 3 / (np.exp(e / TB) + 1) / 1e4) * EMAX / 40000


def solve(law, sp, nz, rmax=80.0, tend=1600.0, ntheta=6, ramp=None):
    dr = rmax / nz; r = (np.arange(nz) + 0.5) * dr; ri = np.arange(nz + 1) * dr
    ka, ks, kt = opacity(r); eta = ka * blackbody()
    mu, wt = np.polynomial.legendre.leggauss(max(2, 2 * ntheta)); mu, wt = mu[ntheta:], wt[ntheta:]; st = np.sqrt(1 - mu ** 2)
    if sp == 0: st, wt = np.array([0.0]), np.array([1.0])
    elif ntheta == 0: st, wt = np.array([np.sqrt(2 / 3)]), np.array([1.0])       # the latitude that stands for the average in 1.5D
    b1 = omega(law, sp, r)[None] * r[None] * st[:, None]; b = b1 * (ramp(0.0) if ramp else 1.0); g = 1 / np.sqrt(1 - b ** 2); one = np.ones_like(b)
    U = np.zeros(b.shape + (3,)); U[..., 0] = 1e-12
    kpp, krp, krr = one / 3, 0 * one, one / 3                      # K/J in the gas frame
    dt = 0.35 * dr

    def boost(kpp, krp):                                           # (E, F_r, F_phi) = M (J, H_r, H_phi) with K = k J
        M = np.zeros(b.shape + (3, 3))
        M[..., 0, 0] = g ** 2 * (1 + b ** 2 * kpp); M[..., 0, 2] = 2 * g ** 2 * b
        M[..., 1, 0] = g * b * krp; M[..., 1, 1] = g
        M[..., 2, 0] = g ** 2 * b * (1 + kpp); M[..., 2, 2] = g ** 2 * (1 + b ** 2)
        return M

    def sources():                                                 # S = S0 + S1 (J, H_r, H_phi), four-force boosted to the lab
        S = np.zeros(b.shape + (3, 3)); S[..., 0, 0] = -g * ka; S[..., 0, 2] = -g * b * kt; S[..., 1, 1] = -kt; S[..., 2, 0] = -g * b * ka; S[..., 2, 2] = -g * kt
        return S, np.stack([g * eta, 0 * one, g * b * eta], -1)

    S, S0 = sources()

    def closure(w):
        J = np.maximum(w[..., 0], 1e-300); hr, hp = w[..., 1] / J, w[..., 2] / J; h2 = np.minimum(hr ** 2 + hp ** 2, 1.0); f = np.sqrt(h2)
        chi = 1 / 3 + (3 * h2 - h2 * f + 3 * h2 ** 2) * 2 / 15; n = np.maximum(hr ** 2 + hp ** 2, 1e-300); a, c = (3 * chi - 1) / 2, (1 - chi) / 2
        return a * hp * hp / n + c, a * hr * hp / n, a * hr * hr / n + c, chi

    def limited(q):                                                # values at both sides of the inner interfaces, minmod
        d = np.diff(q, axis=1); s = np.zeros_like(q); s[:, 1:-1] = np.where(d[:, 1:] * d[:, :-1] > 0, np.sign(d[:, 1:]) * np.minimum(abs(d[:, 1:]), abs(d[:, :-1])), 0)
        return (q + 0.5 * s)[:, :-1], (q - 0.5 * s)[:, 1:]

    hist = []
    for it in range(int(tend / dt)):
        if ramp: b = b1 * ramp(it * dt); g = 1 / np.sqrt(1 - b ** 2); S, S0 = sources()
        w = np.linalg.solve(boost(kpp, krp), U[..., None])[..., 0]; J = w[..., 0]; kpp, krp, krr, chi = closure(w)
        Prr = krr * J; Prp = g * (krp * J + b * w[..., 1]); Ptt = J - (krr + kpp) * J
        Ppp = g ** 2 * (kpp * J + 2 * b * w[..., 2] + b ** 2 * J)
        E, Fr, Fp = U[..., 0], U[..., 1], U[..., 2]
        c = (3 * chi - 1) / 2 + 1.5 * (1 - chi) / np.sqrt(3); c = np.maximum(c[:, 1:], c[:, :-1])
        flux = []
        for u, p in ((E, Fr), (Fr, Prr), (Fp, Prp)):
            uL, uR = limited(u); pL, pR = limited(p); f = np.zeros((b.shape[0], nz + 1)); f[:, 1:-1] = 0.5 * (pL + pR) - 0.5 * c * (uR - uL)
            f[:, -1] = p[:, -1] * (r[-1] / ri[-1]) ** 2; flux.append(f)
        flux[1][:, 0] = Prr[:, 0]
        Us = U.copy()
        Us[..., 0] -= dt * np.diff(ri ** 2 * flux[0], axis=1) / (r ** 2 * dr)
        Us[..., 1] -= dt * (np.diff(ri ** 2 * flux[1], axis=1) / (r ** 2 * dr) - (Ptt + Ppp) / r)
        Us[..., 2] -= dt * np.diff(ri ** 3 * flux[2], axis=1) / (r ** 3 * dr)
        for _ in range(3):                                         # implicit sources, closure iterated
            M = boost(kpp, krp); w = np.linalg.solve(M - dt * S, (Us + dt * S0)[..., None])[..., 0]; kpp, krp, krr, chi = closure(w)
        U = (boost(kpp, krp) @ w[..., None])[..., 0]
        k = np.searchsorted(ri, 70.0); A = (4 * np.pi) ** 2
        hist.append(((it + 1) * dt, A * ri[k] ** 2 * np.sum(wt * flux[0][:, k]), A * ri[k] ** 3 * np.sum(wt * st * flux[2][:, k])))
    h = np.array(hist); n = int(100 / dt); w = np.linalg.solve(boost(kpp, krp), U[..., None])[..., 0]
    return dict(r=r, L=h[-n:, 1].mean(), Jdot=h[-n:, 2].mean(), hist=h, drift=h[-n:, 1].mean() / h[-2 * n:-n, 1].mean() - 1,
                E=wt @ U[..., 0], Fr=wt @ U[..., 1], Fphi_over_E=U[-1 if sp == 0 else np.argmax(st), :, 2] / U[-1 if sp == 0 else np.argmax(st), :, 0],
                Eobs=wt @ w[..., 0], Fobs=wt @ w[..., 1], Hphi_over_J=(w[..., 2] / w[..., 0])[np.argmax(st)], vmax=b.max())


def rotating(law, sp, nz, scheme="new", rmax=80.0, tend=1600.0, ramp=None):
    """The same sphere in the frame that rotates with the gas, same numerics as solve() with ntheta = 0. E, F and A (angular momentum) as in GR1D.
    scheme: old    first order j F, P_rphi from j                                      (GR1D until 28 Dec 2026)
            steady A with the scheme of E and F, P_rphi from the closure, without the terms that vanish in steady state
            new    steady, and at the end of a step E - d(vphi F_phi), F - d(vphi P_rphi)       (GR1D now)
            exact  everything: gam (E + vphi F_phi), gam (F + vphi P_rphi) advance, F_phi in the closure"""
    dr = rmax / nz; r = (np.arange(nz) + 0.5) * dr; ri = np.arange(nz + 1) * dr; dt = 0.35 * dr; kt = opacity(r)[2]; ka = opacity(r)[0]; eta = ka * blackbody()
    w1 = omega(law, sp, r) * np.sqrt(2 / 3) if sp else 0 * r
    E, F, A, Q, S, pq = np.full(nz, 1e-12), 0 * r, 0 * r, 0 * r, 0 * r, np.full(nz, 1 / 3); hist = []

    def limited(q):
        d = np.diff(q); s = np.zeros(nz); s[1:-1] = np.where(d[1:] * d[:-1] > 0, np.sign(d[1:]) * np.minimum(abs(d[1:]), abs(d[:-1])), 0)
        return (q + 0.5 * s)[:-1], (q - 0.5 * s)[1:]

    div = lambda q: np.diff(ri ** 2 * q) / (r * r * dr)
    k = np.searchsorted(ri, 70.0); fac0 = ramp(0.0) if ramp else 1.0; ex = scheme == "exact"
    Qs, Ss = 0 * r, 0 * r; b0 = w1 * fac0 * r; g0 = 1 / np.sqrt(1 - b0 * b0)
    for it in range(int(tend / dt)):
        w = w1 * (ramp(it * dt) if ramp else 1.0); b = w * r; g = 1 / np.sqrt(1 - b * b); wp = np.gradient(w, r); jg = g * b * r
        # gam changed since the last step: conserved are gam (E + b Fphi), gam (F + b S) and A
        dE = g0 * E - (g - g0) * pq * E
        if ex: dE = g0 * (E + b0 * Q) - (g - g0) * pq * E - g ** 3 * (b - b0) * Q; dF = g0 * (F + b0 * S)
        else:
            dF = g0 * F
            if scheme == "new": dE = dE - g ** 3 * (b - b0) * Qs
        E, F = dE / g, dF / g
        for _ in range(6 if ex else 1):
            Q = (A / (r * g * g) - b * E * (1 + pq)) / (1 + b * b); hq = (Q / E) ** 2 if ex else 0 * E
            h2 = np.minimum((F / E) ** 2 + hq, 1.0); f = np.sqrt(h2); chi = 1 / 3 + (3 * h2 - h2 * f + 3 * h2 * h2) * 2 / 15; a, c0 = (3 * chi - 1) / 2, (1 - chi) / 2
            nq = hq / np.maximum(h2, 1e-300); pq = c0 + a * nq                 # part of the flux along the rotation
            S = np.where(h2 > 1e-12, a / np.maximum(h2, 1e-12), 0.6) * F * Q / E
            if scheme == "old": S = (A / (g * E * (1 + pq)) - jg) * F / (g * r)
            if ex: E = dE / g - b * Q; F = dF / g - b * S
        P = (a * (1 - nq) + c0) * E; c = a + 1.5 * (1 - chi) / np.sqrt(3); c = np.maximum(c[1:], c[:-1]); fl = []
        for u, p in ((E, F), (F, P), (A / r, g * b * F + g * S)):
            uL, uR = limited(u); pL, pR = limited(p); q = np.zeros(nz + 1); q[1:-1] = 0.5 * (pL + pR) - 0.5 * c * (uR - uL); q[-1] = p[-1] * (r[-1] / ri[-1]) ** 2; fl.append(q)
        fl[1][0] = P[0]; fa = ri * fl[2]
        if scheme == "old": j = A / (g * E * (1 + pq)); fa[1:-1] = np.where(fl[0][1:-1] >= 0, j[:-1], j[1:]) * fl[0][1:-1]; fa[-1] = j[-1] * fl[0][-1]
        # E, F with implicit absorption and scattering, then A
        En = (g * E + dt * (-div(fl[0]) + g * g * w * w * r * F - g * g * r * wp * S + eta)) / (g + dt * ka)
        Fn = (g * F + dt * (-div(fl[1]) + (E - P) / r + g * g * w * w * r * E * (1 + pq) + 2 * g * g * w * Q)) / (g + dt * kt)
        cc = dt * kt / (1 + b * b); An = (A - dt * div(fa) - dt * jg * (ka * En - eta) + cc * jg * En * (1 + pq)) / (1 + cc / g)
        if ex:                                                     # gam (E + b Fphi) advances, not gam E
            for _ in range(3): Qn = (An / (r * g * g) - b * En * (1 + pq)) / (1 + b * b); En = (g * (E + b * Q) + dt * (-div(fl[0]) + g * g * w * w * r * F - g * g * r * wp * S + eta) - g * b * Qn) / (g + dt * ka)
            Sn = np.where(h2 > 1e-12, a / np.maximum(h2, 1e-12), 0.6) * Fn * Qn / En; Fn += b * (S - Sn) / (1 + dt * kt / g)
            An = (A - dt * div(fa) - dt * jg * (ka * En - eta) + cc * jg * En * (1 + pq)) / (1 + cc / g); Q, S = Qn, Sn
        if scheme == "new":                                        # Qs, Ss: vphi F_phi and vphi P_rphi / vphi of the last step
            Qn = (An / (r * g * g) - b * En * (1 + pq)) / (1 + b * b); Sn = np.where(h2 > 1e-12, a / np.maximum(h2, 1e-12), 0.6) * Fn * Qn / np.maximum(En, 1e-30)
            En = En - (b * Qn - b0 * Qs) / (1 + dt * ka / g); Fn = Fn - (b * Sn - b0 * Ss) / (1 + dt * kt / g); Qs, Ss = Qn, Sn
        E, F, A, b0, g0 = np.maximum(En, 1e-30), Fn, An, b, g
        hist.append(((it + 1) * dt, (4 * np.pi * ri[k]) ** 2 * fl[0][k], (4 * np.pi * ri[k]) ** 2 * fa[k] * np.sqrt(2 / 3)))
    h = np.array(hist); n = int(100 / dt)
    return dict(r=r, L=h[-n:, 1].mean(), Jdot=h[-n:, 2].mean(), hist=h, E=E, F=F, Fphi_over_E=Q / E)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--rotating"]; law, sp, nz = int(a[0]), float(a[1]), int(a[2])
    if len(a) < len(sys.argv) - 1:                                 # table of the three schemes against the lab frame, sin^2(theta) = 2/3
        z = solve(law, 0.0, nz)["L"]; d = solve(law, sp, nz, ntheta=0)
        for s in ("old", "steady", "new", "exact"):
            z1 = rotating(law, 0.0, nz, s)["L"]; d1 = rotating(law, sp, nz, s)
            print("law %d speed %.2f zones %d, rotating frame %-5s against the lab: luminosity %+.3f%%, angular momentum loss %.4f" % (law, sp, nz, s, 100 * (d1["L"] / z1 / (d["L"] / z) - 1), d1["Jdot"] / d["Jdot"]))
        raise SystemExit
    d = solve(law, sp, nz, ntheta=int(a[4]) if len(a) > 4 else 6)
    print("lab M1 law %d speed %.2f zones %d: energy %.6e  J %.5e  change of L %.1e; largest F_phi/E in the lab %.3f, in the frame of the gas %.4f" % (
        law, sp, nz, d["L"], d["Jdot"], d["drift"], abs(d["Fphi_over_E"]).max(), abs(d["Hphi_over_J"]).max()))
    if len(a) > 3: np.savez(a[3], **d)
