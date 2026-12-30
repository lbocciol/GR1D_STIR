#!/usr/bin/env python3
"""Real stars, M1 against Monte Carlo.   compare_star.py DIR     after run_star.py DIR prep, m1, mc
(1) M1/MC - 1 with rotation and (2) the change by rotation at the same gas profile. Zones: 1x, 2x, 4x those of the run; "inf" extrapolates 2x and 4x
(second order). MC 1x: constant inside the zones of the run, as M1 1x; MC 4x: interpolated, compared with M1 2x, 4x, inf."""
import json, os, re, sys
D = sys.argv[1]; NA = float("nan"); SP = ("nue ", "anue", "nux "); K = ("energy", "mean", "number", "J")


def rd(p):
    if not os.path.exists(p): return None
    s = [l for l in open(p) if l.startswith("{")]
    return json.loads(re.sub(r"(\d)\.([,}])", r"\1.0\2", s[0])) if s else None


def m1(n, m, z, g, s, v="2"): return rd("%s/out/m1_%s_%s_z%d_g%d_s%d_l%s" % (D, n, m, z, g, s, v))
def mc(n, m, z, s): return rd("%s/out/mc_%s_%s_z%d_g12_s%d" % (D, n, m, z, s))
def val(a, k): return NA if a is None else (a[k][0] if isinstance(a[k], list) else a[k])
def err(a, k): return NA if a is None else a[k][1] / abs(a[k][0])
def ext(c, f): return f + (f - c) / 3


if __name__ == "__main__":
    for n in json.load(open(D + "/rin.json")):
        print("\n==== %s ====   M1/MC - 1 [%%] with rotation" % n)
        print("                 as in the run (1x, 12) | zones 1x 2x 4x inf (12 groups) | groups 12 24 48 (1x) | 2x, 24 | MC error | MC 1x/4x - 1")
        for s in 0, 1, 2:
            for k in K:
                c1, c4 = mc(n, "rot", 1, s), mc(n, "rot", 4, s); f = lambda z, g, c: 100 * (val(m1(n, "rot", z, g, s), k) / val(c, k) - 1)
                x2, x4 = f(2, 12, c4), f(4, 12, c4)
                print(("  %s %-7s %8.2f               | %6.2f %6.2f %6.2f %6.2f     | %6.2f %6.2f %6.2f | %6.2f | %5.2f | %6.2f" % (SP[s], k, f(1, 12, c1), f(1, 12, c4), x2, x4, ext(x2, x4), f(1, 12, c1), f(1, 24, c1), f(1, 48, c1), f(2, 24, c4), 100 * err(c4, k), 100 * (val(c1, k) / val(c4, k) - 1))).replace("nan", " - "))
        print("  change by rotation [%]:  MC 4x (error) | M1 4x, 12 groups | 1x: level 0, 1, 2, 2 without shear | 12, 24, 48 groups | MC 1x")
        for s in 0, 1, 2:
            for k in "energy", "mean":
                e = lambda a, b: 100 * (val(a, k) / val(b, k) - 1); a, b = mc(n, "rot", 4, s), mc(n, "norot", 4, s)
                L = lambda z, g, v="2": e(m1(n, "rot", z, g, s, v), m1(n, "norot", z, g, s))
                print(("  %s %-7s            %6.2f (%.2f) | %6.2f | %6.2f %6.2f %6.2f %6.2f | %6.2f %6.2f %6.2f | %6.2f" % (SP[s], k, e(a, b), 100 * (err(a, k) ** 2 + err(b, k) ** 2) ** .5 if a and b else NA, L(4, 12), L(1, 12, "0"), L(1, 12, "1"), L(1, 12), L(1, 12, "3"), L(1, 12), L(1, 24), L(1, 48), e(mc(n, "rot", 1, s), mc(n, "norot", 1, s)))).replace("nan", " - "))
        a = [mc(n, "rot", 4, s) for s in (0, 1, 2)]
        if all(a): print("  by direction, energy per angle bin / mean, equator to pole:", " | ".join(SP[s] + " " + " ".join("%.3f" % (x * 5 / sum(a[s]["angle_energy"])) for x in a[s]["angle_energy"]) for s in (0, 1, 2)))
