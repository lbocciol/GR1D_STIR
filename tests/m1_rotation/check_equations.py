#!/usr/bin/env python3
"""Checks the identities used in docs/M1_rotation.tex with sympy. Every line must print ok."""
import sympy as sp

bad = 0


def check(name, expr):
    global bad
    ok = sp.simplify(sp.expand(expr)) == 0
    if not ok:                                            # square roots: also numerically
        f = sorted(expr.free_symbols, key=str); ok = all(abs(complex(expr.evalf(30, subs={s: sp.Rational(3 + 2 * i + n, 17 + 5 * i) for i, s in enumerate(f)}))) < 1e-20 for n in range(4))
    bad += not ok
    print("ok  " if ok else "FAIL", name)


v, vp, r, E, F, P, Pp, Fp, s, k, dt, A, As, X = sp.symbols("v v_phi r E F P P_phi F_phi s kappa dt A A_star X", positive=True)
Gt, Gr, Gp = sp.symbols("G_t G_r G_phi", real=True)
tt = sp.Rational(2, 3)
W = 1 / sp.sqrt(1 - v ** 2 - tt * vp ** 2); WM = sp.sqrt(1 + W ** 2 * v ** 2); g = W / WM; vM = W * v / WM

# frame
check("W_M^2 (1-v_M^2) = 1", WM ** 2 * (1 - vM ** 2) - 1)
check("v_M = gamma v", vM - g * v)
check("1/gamma^2 = 1 - 2/3 vphi^2, also with radial motion", 1 / g ** 2 - 1 + tt * vp ** 2)
check("heat at fixed angular momentum", W * (Gt / g - v * Gr) - WM * (Gt - vM * Gr))
# old scheme, source s per four-volume isotropic in the gas frame, a = W^2 (1-v^2)
a = W ** 2 * (1 - v ** 2)
check("old: number rate W(dE - v dF) = a s", W * (W * s - v * W * v * s) - a * s)
check("old: heat W(dtau - v dS_r) = a s", W * (W * s - v * W * v * s) - a * s)
W0 = W.subs(v, 0); a0 = a.subs(v, 0)
check("old, v = 0: dJ/dt = W^3 s is a^2 times s/gamma", W0 ** 3 * s - a0 ** 2 * s / g.subs(v, 0))
check("old, v = 0: scattering drag W^3 kappa F is a^2 times kappa F/gamma", W0 ** 3 * k - a0 ** 2 * k / g.subs(v, 0))
check("old, v = 0: absorption drag W kappa F is a times kappa F/gamma", W0 * k - a0 * k / g.subs(v, 0))

# exact boost along phi, any latitude: here gamma belongs to vphi itself
b = sp.symbols("beta", positive=True); G = 1 / sp.sqrt(1 - b ** 2)
L = sp.Matrix([[G, 0, G * b], [0, 1, 0], [G * b, 0, G]]); T = sp.Matrix([[E, F, Fp], [F, P, 0], [Fp, 0, Pp]]); TL = L * T * L.T
check("lab T^t_phi", TL[0, 2] - G ** 2 * (b * (E + Pp) + (1 + b ** 2) * Fp))
check("lab T^r_phi without P'rphi", TL[1, 2] - G * b * F)
check("F'phi from A", sp.solve(TL[0, 2] - A / r, Fp)[0] - (A / (r * G ** 2) - b * (E + Pp)) / (1 + b ** 2))
GL = L * sp.Matrix([Gt, Gr, Gp])
check("lab torque", r * GL[2] - r * (G * b * Gt + G * Gp))
check("energy with the torque = energy at fixed L + v_phi x force", GL[0] - (Gt / G + b * GL[2]))

# implicit step for A in one zone, as in M1_angmom.F90
ga, c, EP, src = sp.symbols("gamma c E_P s_3", positive=True)
# A = As - dt [jgas src + r gamma kappa' F'phi], c = dt kappa'/(1+vphi^2)
sol = sp.solve(A - As + dt * ga * vp * r * src + c * r * ga * (A / (r * ga ** 2) - vp * EP), A)[0]
check("implicit solution", sol - (As - dt * ga * vp * r * src + c * ga * vp * r * EP) / (1 + c / ga))
check("opaque limit A = gamma jgas (E+Pphi)", sp.limit(sol, c, sp.oo) - ga * (ga * vp * r) * EP)
check("transparent limit A = A*", sol.subs({c: 0, src: 0}) - As)

# shift of the energies: eps/gamma + 2/3 Omega j_nu constant, eps in the frame of the observer
R = sp.symbols("R", positive=True); Om = sp.Function("Omega")(R); gg = 1 / sp.sqrt(1 - tt * (Om * R) ** 2)
j = sp.symbols("j", positive=True)
gs = sp.diff(sp.log(gg), R) - tt * gg * j * sp.diff(Om, R)
check("trapped: g = 2/3 gamma^2 Omega^2 r", gs.subs(j, gg * Om * R ** 2) - tt * gg ** 2 * Om ** 2 * R)
O0 = sp.symbols("Omega_0", positive=True)
check("rigid: g = dln(gamma)/dr for any j", (gs - sp.diff(sp.log(gg), R)).subs(Om, O0).doit())
eps = sp.Function("epsilon")(R)
check("g from the constancy of eps/gamma + 2/3 Omega (j eps)", sp.diff(eps / gg, R).subs(sp.diff(eps, R), eps * gs) + tt * (j * eps) * sp.diff(Om, R))
# spin up at fixed r: work of Pphi and the rotational energy cancel
w = sp.symbols("w", positive=True); gw = 1 / sp.sqrt(1 - tt * (w * r) ** 2)
check("spin up: dE = -(E+Pphi) dln(gamma) and 2/3 A dOmega cancel", -(E + Pp) * sp.diff(sp.log(gw), w) + tt * gw ** 2 * w * r ** 2 * (E + Pp))

# shear of the rotating observer, u = gamma (1, Omega), and radiative viscosity (equatorial plane, gamma of vphi itself)
gq = 1 / sp.sqrt(1 - (Om * R) ** 2); ut, up = -gq, gq * Om * R ** 2; et, ep = gq * Om * R, gq / R
sh = et * sp.diff(ut, R) + ep * (sp.diff(up, R) - up / R) + ep * (-up / R)
check("2 sigma_r,phi = gamma^2 r dOmega/dr", sh - gq ** 2 * R * sp.diff(Om, R))
m, f = sp.symbols("mu varphi", real=True)
avg = sp.integrate(sp.integrate(m ** 2 * (1 - m ** 2) * sp.cos(f) ** 2, (m, -1, 1)), (f, 0, 2 * sp.pi)) / (4 * sp.pi)
check("<n_r^2 n_phi^2> = 1/15, constant opacity: 4 x 1/15 = 4/15", 4 * avg - sp.Rational(4, 15))
u = sp.symbols("u", positive=True)
check("-int e^3 (e df/de) de = 4 int e^3 f de (f = exp(-e))", -sp.integrate(u ** 4 * sp.diff(sp.exp(-u), u), (u, 0, sp.oo)) - 4 * sp.integrate(u ** 3 * sp.exp(-u), (u, 0, sp.oo)))
O1 = sp.symbols("Omega_1", real=True)                     # dOmega/dr
Prp = -sp.Rational(4, 15) * E / k * ga ** 2 * r * O1
s_ = sp.symbols("s", real=True)
check("viscosity (4+s)/15 for lambda ~ eps^s, here s = -2: 2/15", -sp.integrate(u ** 4 * u ** -2 * sp.diff(sp.exp(-u), u), (u, 0, sp.oo)) / sp.integrate(u ** 3 * u ** -2 * sp.exp(-u), (u, 0, sp.oo)) - 2)
# exact projections of div T = 0 on the rotating observer
tm = sp.symbols("t"); f_ = [sp.Function(n)(R, tm) for n in ("E F P T Q K S").split()]; e_, fr, pr, pt, pq, fq, ps = f_
Bo = sp.Matrix([[gq, 0, gq * Om * R], [0, 1, 0], [gq * Om * R, 0, gq]]); Tb = Bo * sp.Matrix([[e_, fr, fq], [fr, pr, ps], [fq, ps, pq]]) * Bo.T
dv = lambda q: sp.diff(R ** 2 * q, R) / R ** 2
en = sp.diff(Tb[0, 0], tm) + dv(Tb[0, 1]); mr = sp.diff(Tb[0, 1], tm) + dv(Tb[1, 1]) - (pt + Tb[2, 2]) / R; am = sp.diff(R * Tb[0, 2], tm) + dv(R * Tb[1, 2])
check("exact energy equation", gq * (en - Om * am) - (sp.diff(gq * (e_ + Om * R * fq), tm) + dv(fr) - gq ** 2 * Om ** 2 * R * fr + gq ** 2 * R * sp.diff(Om, R) * ps))
check("exact flux equation", mr - (sp.diff(gq * (fr + Om * R * ps), tm) + dv(pr) - (pt + pq) / R - gq ** 2 * Om ** 2 * R * (e_ + pq) - 2 * gq ** 2 * Om * fq))
check("work of the shear", -tt * ga * O1 * (r * ga * Prp) - tt * sp.Rational(4, 15) * E / k * ga ** 4 * (r * O1) ** 2)
print("all ok" if not bad else "%d FAILED" % bad)
raise SystemExit(bad > 0)
