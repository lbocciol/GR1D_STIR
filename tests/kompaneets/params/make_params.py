#!/usr/bin/env python3
"""Fill params/base.par: make_params.py out.par KEY=VALUE ...   (run from the repository root)

KOMP=absent leaves the flag out of the file (tests the default); KOMP=0/1 and SUPP=0/1 set it.
Frozen matter: HYDRO=0 VORDER=0 (velocities zero in the transport). NES=0: no electron scattering.
"""
import os, re, sys
home = os.path.expanduser("~")
val = dict(PROFILE=home + "/profiles/Farmer2016/mesa20.short", EOS="../Tables/EOS/SFHo_low.h5",
           NULIB="../Tables/NuLib/NuLib_SFHo_noweakrates_new_ng12.h5", NG="12", NTMAX="100000000",
           TEND="2.0d0", WALL="1.0d6", RESTART="0", RESTART_FILE="", DTRESTART="0.005d0", CFL3="0.5d0",
           KOMP="absent", SUPP="0", HYDRO="1", VORDER="-1", NES="1")
out = sys.argv[1]
for a in sys.argv[2:]:
    k, v = a.split("=", 1)
    if k not in val and k != "OUTDIR":
        sys.exit("unknown key " + k)
    val[k] = v
komp, supp = val.pop("KOMP"), val.pop("SUPP")
nes = int(val.pop("NES"))
val["NES1"], val["NES2"] = str(nes), str(2 * nes)      # explicit, implicit around bounce
val["KOMPANEETS"] = "" if komp == "absent" else \
    "####### Kompaneets neutrino-nucleon scattering #######\ndo_kompaneets = %s\nkompaneets_suppression = %s" % (komp, supp)
t = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "base.par")).read()
t = re.sub(r"@(\w+)@", lambda m: val[m.group(1)], t)
open(out, "w").write(t)
