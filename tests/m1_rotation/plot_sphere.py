#!/usr/bin/env python3
"""Figure of docs/M1_rotation.tex: rotating sphere, M1 against Monte Carlo.  plot_sphere.py DIR_MC DIR_M1 OUT.pdf"""
import json, re, sys
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt

mc, m1, out = sys.argv[1:4]


def read(p):
    t = open(p).read()
    if t.startswith("{"): d = json.loads(t); return [d[k][0] for k in ("number", "energy", "mean", "J")]
    return [float(a) for a in re.search(r"number\s+(\S+).*?energy\s+(\S+)\s+mean energy\s+(\S+)\s+J\s+(\S+)", t).groups()]


plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm", "axes.spines.top": False, "axes.spines.right": False})
cases = [(l, e) for e in "02" for l in "123"]
names = {"1": "rigid", "2": r"constant $j$ outside", "3": "fast thin layer"}
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.9), sharey=True, gridspec_kw=dict(wspace=0.12, left=0.265, right=0.985, bottom=0.27, top=0.9))
y = [0, 1, 2, 3.6, 4.6, 5.6]
for i, (l, e) in enumerate(cases):
    z, c = read("%s/mc_1_0_%s_1" % (mc, e)), read("%s/mc_%s_0.4_%s_1" % (mc, l, e)); z1 = read("%s/m1_1_0_%s_2_160_18_1" % (m1, e))
    M = {v: read("%s/m1_%s_0.4_%s_%d_160_18_1" % (m1, l, e, v)) for v in (1, 2)}
    for a, k in ((0, 2), (1, 1)):
        q = [100 * (M[1][k] / z1[k] - 1), 100 * (M[2][k] / z1[k] - 1), 100 * (c[k] / z[k] - 1)]
        ax[a].plot([min(q), max(q)], [y[i]] * 2, color="0.85", lw=1, zorder=0)
        ax[a].plot(q[0], y[i], "o", mfc="white", mec="0.45", ms=6, label="level 1" if i == 0 else None)
        ax[a].plot(q[1], y[i], "o", color="#0072B2", ms=6, label="level 2" if i == 0 else None)
        ax[a].plot(q[2], y[i], "D", color="black", ms=4.5, label="Monte Carlo" if i == 0 else None)
    ax[2].plot([0, 1], [y[i]] * 2, color="0.85", lw=1, zorder=0)
    ax[2].plot(0, y[i], "o", mfc="white", mec="0.45", ms=6); ax[2].plot(M[2][3] / c[3], y[i], "o", color="#0072B2", ms=6); ax[2].plot(1, y[i], "D", color="black", ms=4.5)
ax[0].set_yticks(y); ax[0].set_yticklabels([names[l] for l, e in cases]); ax[0].invert_yaxis()
for v, s in ((1, r"$\kappa$ constant"), (4.6, r"$\kappa\propto\epsilon^2$")):
    ax[0].text(-1.0, v, s, transform=ax[0].get_yaxis_transform(), rotation=90, va="center", ha="center")
for a, s in zip(ax, ("mean energy [%]", "luminosity [%]", "angular momentum loss\nrelative to Monte Carlo")):
    a.set_xlabel(s); a.tick_params(axis="y", length=0); a.set_axisbelow(True); a.xaxis.grid(True, color="0.93")
ax[0].set_xlim(-0.8, 13); ax[1].set_xlim(-1, 21); ax[2].set_xlim(-0.08, 1.25)
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.6, -0.02))
fig.savefig(out)
