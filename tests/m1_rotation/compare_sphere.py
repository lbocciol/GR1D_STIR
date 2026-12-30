#!/usr/bin/env python3
"""Rotating sphere: M1 against Monte Carlo.  compare_sphere.py MCDIR M1DIR
Mean energy and luminosity as change by rotation in %, angular momentum loss as M1/MC. "inf": M1 extrapolated to infinitely fine zones from
160 and 320 zones (second order), "groups": change from 18 to 72 groups. "miss": what M1 (inf) lacks of the effect, in % of the effect."""
import json, os, re, sys
MC, D = sys.argv[1:3]


def mc(l, s, e, t="1"):
    p = "%s/mc_%s_%s_%s_%s" % (MC, l, s, e, t)
    return json.loads(open(p).read()) if os.path.exists(p) else None


def m1(l, s, e, v="2", n="160", g="18", t="1"):
    p = "%s/m1_%s_%s_%s_%s_%s_%s_%s" % (D, l, s, e, v, n, g, t)
    m = re.search(r"number\s+(\S+)\s+energy\s+(\S+)\s+mean energy\s+(\S+)\s+J\s+(\S+)", open(p).read()) if os.path.exists(p) else None
    return dict(zip(("number", "energy", "mean", "J"), map(float, m.groups()))) if m else None


def eff(a, z, k): return 100 * (a[k] / z[k] - 1) if a and z else float("nan")
def rich(c, f): return f + (f - c) / 3


if __name__ == "__main__":
    for e in "0", "2":
        for t in "1", "0.25", "4":
            z = mc("1", "0", e, t)
            print("\nopacity ~ energy^%s, times %s. No rotation: M1/MC - 1 [%%], 80, 160, 320, 640 zones | 9, 36, 72 groups" % (e, t))
            for k in "number", "energy", "mean":
                r = lambda **a: "%7.2f" % (100 * (m1("1", "0", e, t=t, **a)[k] / z[k][0] - 1)) if m1("1", "0", e, t=t, **a) else "    -  "
                print("  %-7s" % k, *(r(n=n) for n in ("80", "160", "320", "640")), "|", *(r(g=g) for g in ("9", "36", "72")), "  (MC error %.3f)" % (100 * z[k][1] / z[k][0]))
            print("  law speed |          mean energy [%]: old  frame | new 80 160 320 640 inf | groups |  MC  error miss ||  luminosity: the same || J, M1/MC: 80 160 320 640 inf | groups | MC error %")
            for l in "123":
                for s in "0.1", "0.2", "0.4", "0.6":
                    c = mc(l, s, e, t)
                    if not c: continue
                    o = "  %s   %s  " % (l, s)
                    for k in "mean", "energy":
                        f = lambda v="2", n="160", g="18": eff(m1(l, s, e, v, n, g, t), m1("1", "0", e, "2", n, g, t), k)
                        x = 100 * (c[k][0] / z[k][0] - 1); dx = 100 * ((c[k][1] / c[k][0]) ** 2 + (z[k][1] / z[k][0]) ** 2) ** .5; inf = rich(f(n="160"), f(n="320"))
                        o += "|| %6.2f %6.2f | %6.2f %6.2f %6.2f %6.2f %6.2f | %5.2f | %6.2f %4.2f %5.1f " % (f("0"), f("1"), f(n="80"), f(), f(n="320"), f(n="640"), inf, f(g="72") - f(), x, dx, 100 * (1 - inf / x))
                    j = lambda n="160", g="18": (m1(l, s, e, "2", n, g, t) or {"J": float("nan")})["J"] / c["J"][0]
                    print((o + "|| %.3f %.3f %.3f %.3f %.3f | %6.3f | %.2f" % (j("80"), j(), j("320"), j("640"), rich(j(), j("320")), j(g="72") - j(), 100 * c["J"][1] / c["J"][0])).replace("nan", " - "))
