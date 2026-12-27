#!/usr/bin/env python3
"""Restart file on another energy grid: regrid_dump.py in.h5 nulib_table.h5 out.h5
The occupation f and F/E are interpolated in energy; only a starting point for runs with frozen matter."""
import sys
import h5py, numpy as np
src, tab, out = sys.argv[1:4]
MEV = 1.60217733e-6 * 5.59424238e-55
with h5py.File(tab, "r") as t:
    e1, w1 = t["neutrino_energies"][()], t["bin_widths"][()]
n1 = len(e1)
with h5py.File(src, "r") as a, h5py.File(out, "w") as b:
    e0, w0 = a["nulibtable_energies"][()] / MEV, a["nulibtable_ewidths"][()]
    n0 = len(e0)
    def interp(y):                                      # along axis 0 = group, linear in e, constant outside
        i = np.clip(np.searchsorted(e0, e1) - 1, 0, n0 - 2)
        c = np.clip((e1 - e0[i]) / (e0[i + 1] - e0[i]), 0, None).reshape((-1,) + (1,) * (y.ndim - 1))
        return y[i] * (1 - c) + y[i + 1] * c
    c0, c1 = (w0 * e0 ** 3)[:, None, None], (w1 * e1 ** 3)[:, None, None]
    def moments(q):
        E = np.maximum(q[0], 1e-100)
        En = np.maximum(np.exp(np.clip(interp(np.log(E / c0)), -230, None)) * c1, 1e-100)
        r = [En, np.clip(interp(q[1] / E), -2, 2) * En]
        return np.array(r + ([interp(q[2])] if len(q) > 2 else []))
    for k in a:
        v = a[k][()]
        if k in ("q_M1", "q_M1_fluid"):
            v = moments(v)
        elif k == "eas":
            v = np.array([interp(x) for x in v])
        elif k == "number_groups":
            v = np.array([n1], dtype=v.dtype)
        elif k == "nulibtable_energies":
            v = e1 * MEV
        elif k == "nulibtable_ewidths":
            v = w1
        elif v.ndim > 1 and n0 in v.shape:
            sys.exit("unknown dataset with an energy dimension: " + k)
        d = b.create_dataset(k, data=v, dtype=a[k].dtype)
