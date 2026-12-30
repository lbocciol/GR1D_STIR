#!/usr/bin/env python3
"""What makes M1 differ from the exact solution of the rotating sphere: its closure or its treatment of angular momentum?
A copy of the M1 routines in which the Eddington factor and/or Fphi, Prphi (and the third moment Qrrphi) are read from the exact solution
instead of being computed. Speed 0.1, compared with exact_sphere.py (change per speed^2).
  closure_or_angmom.py DIR build            copy src/M1 to DIR/s, insert the pieces, compile
  closure_or_angmom.py DIR run EXACT [ZONES]    EXACT: prefix of the files of exact_sphere.py (EXACT0.json, EXACT0_tables.npz, EXACT2...). On a compute node
  closure_or_angmom.py DIR table EXACT [ZONES]
  closure_or_angmom.py DIR star EXACT ROT NOROT      frozen star, profiles as for exact_sphere.py (STAR), change of luminosity and mean energy.
                                                     STAR_SCALE (default 1): all vphi times this, for stars that rotate too fast for second order
Variants: M M1 as it is. C exact Eddington factor, with its change by rotation. P exact Fphi, Prphi, Qrrphi. B both. N as B, Eddington factor without
rotation. G as P, one Fphi/E for all groups. Q as P, Qrrphi = Prphi F/E as in M1. A, D, T, U: Fphi, Prphi, Qrrphi of phi_moments.py
(now, each, two, own; EXACT0_T.npz ...). A must agree with M"""
import json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.abspath(sys.argv[1]) + "/"; SP = .1; NG = 18
HOOK = """module hook
  implicit none
  logical :: hk_phi=.false.,hk_chi=.false.
  real*8, allocatable :: hk_c(:,:),hk_i(:,:),hk_f(:,:),hk_p(:,:),hk_q(:,:),hk_g(:,:),hk_m(:,:)   ! chi centre, chi outer interface, Fphi/E, Prphi/E, Qrrphi/E
end module hook
subroutine hook_read
  use GR1D_module
  use hook
  implicit none
  integer :: u,k,m
  character(300) :: a
  allocate(hk_c(n1,number_groups),hk_i(n1,number_groups),hk_f(n1,number_groups),hk_p(n1,number_groups),hk_q(n1,number_groups),hk_g(n1,number_groups),hk_m(n1,number_groups))
  hk_c = 1.0d0/3.0d0; hk_i = hk_c; hk_f = 0.0d0; hk_p = 0.0d0; hk_q = 0.0d0; hk_g = 0.0d0; hk_m = 0.0d0
  call get_environment_variable("HOOK_FILE",a); if (len_trim(a).eq.0) return
  open(newunit=u,file=a,status="old"); read(u,*) k,m; hk_chi = k.eq.1; hk_phi = m.eq.1
  do k=ghosts1+1,M1_imaxradii
     read(u,*) hk_c(k,:),hk_i(k,:),hk_f(k,:),hk_p(k,:),hk_q(k,:)
  enddo
  close(u); hk_i(ghosts1,:) = hk_c(ghosts1+1,:); hk_i(1:ghosts1-1,:) = hk_i(ghosts1+1:2*ghosts1-1,:); hk_c(1:ghosts1,:) = hk_c(2*ghosts1:ghosts1+1:-1,:)
  do k=M1_imaxradii+1,n1
     hk_c(k,:) = hk_c(M1_imaxradii,:); hk_i(k,:) = hk_i(M1_imaxradii,:)
  enddo
end subroutine hook_read
"""
PATCH = {
    "M1_closure.F90": [("                 !have a(J,H^2) = J/H^2 *(3*chi-1)/2\n", """                 if (hk_chi) then
                    if (h.eq.1) chi = hk_i(max(1,k-1),j)
                    if (h.eq.2) chi = hk_c(k,j)
                    if (h.eq.3) chi = hk_i(k,j)
                 endif
                 !have a(J,H^2) = J/H^2 *(3*chi-1)/2
""")],
    "M1_angmom.F90": [("""                max(0.0d0,1.0d0-2.0d0*abs(q_M1(iz,is,j,2))/(X(iz)*q_M1(iz,is,j,1)))
""", """                max(0.0d0,1.0d0-2.0d0*abs(q_M1(iz,is,j,2))/(X(iz)*q_M1(iz,is,j,1)))
           if (hk_phi) then
              gflux_M1(iz,is) = gcen_M1(iz); hvis_M1(iz,is,j) = 0.0d0; hrot_M1(iz,is,j) = -twothirds*gam_M1(iz)**2*dom*hk_p(iz,j)
              hk_g(iz,j) = twothirds*2.0d0*gam_M1(iz)**2*vphi(iz)/x1(iz)*hk_f(iz,j); hk_m(iz,j) = -twothirds*gam_M1(iz)**2*dom*(hk_q(iz,j)-hk_p(iz,j)*q_M1(iz,is,j,2)/q_M1(iz,is,j,1))
           endif
""")],
    "M1_implicitstep.F90": [("implicit_factor*dts*onealp*(gflux_M1(k,i)+gcen_M1(k)*eddyff(j))", "implicit_factor*dts*onealp*(gflux_M1(k,i)+hk_g(k,j)+gcen_M1(k)*eddyff(j))")],
    "M1_explicitterms.F90": [("alp(k)*hrot_M1(k,i,j)*littlefactors(j,2)", "(alp(k)*hrot_M1(k,i,j)*littlefactors(j,2)+alp(k)*hk_m(k,j)*littlefactors(j,1))")],
    "test_sphere.F90": [("  allocate(prof(n1,2)); prof = 0.0d0\n", "  call hook_read\n  allocate(prof(n1,2)); prof = 0.0d0\n"),
                         ("     call star_run\n", "     call hook_read\n     call star_run\n")]}
SRC = "GR1D_module timers ppm TVD_reconstruction allocate_vars initialize_vars M1/M1_frame M1/M1_angmom M1/M1_reconstruct M1/M1_closure M1/M1_explicitterms M1/M1_implicitstep".split()


def build():
    os.makedirs(D + "s", exist_ok=True)
    for f in ["../../src/%s.F90" % x for x in SRC] + ["test_sphere.F90", "sphere_setup.h"]:
        t = open(os.path.join(HERE, f)).read(); b = os.path.basename(f)
        for a, n in PATCH.get(b, []): assert t.count(a) == 1, (b, t.count(a), a); t = t.replace(a, n)
        if b in PATCH and b != "test_sphere.F90": t, n = re.subn(r"(?m)^( *use GR1D_module)", r"  use hook\n\1", t); assert n
        open(D + "s/" + b, "w").write(t)
    open(D + "s/hook.F90", "w").write(HOOK); t = open(HERE + "/test_frame.F90").read(); open(D + "s/lapack.f90", "w").write(t[t.index("! the two LAPACK routines"):])
    f = "GR1D_module hook timers ppm TVD_reconstruction test_sphere allocate_vars initialize_vars M1_frame M1_angmom M1_reconstruct M1_closure M1_explicitterms M1_implicitstep".split()
    subprocess.run("gcc -O3 -w -include math.h -x c -c sphere_setup.h -o setup.o && gfortran -O2 -fopenmp -ffree-line-length-none -DHAVE_LAPACK=1 %s lapack.f90 setup.o -o ../test_sphere" % " ".join(x + ".F90" for x in f), shell=True, check=True, cwd=D + "s")


edge = lambda s: np.where(s > 3, 6 + 2 * 1.23 * (1.23 ** (s - 3.) - 1) / .23, 2. * s)
def grouped(t, num, den, x, a=None):          # ratio of moments num/den, averaged over the groups with den, at the radii x
    le = np.log(t["e"]); a = edge(np.arange(NG + 1.)) if a is None else a; NG_ = len(a) - 1; r = t["r"]; q = num / np.where(den == 0, 1, den); o = np.zeros((len(x), NG_)); ld = np.log(np.maximum(den, 1e-300))
    for j in range(NG_):
        e = a[j] + (a[j + 1] - a[j]) * (np.arange(20) + .5) / 20; z = np.log(e).clip(le[0], le[-1]); i = np.minimum(np.searchsorted(le, z, "right") - 1, len(le) - 2); f = (z - le[i]) / (le[1] - le[0])
        w = np.exp((1 - f) * ld[:, i] + f * ld[:, i + 1] - ld[:, i[10:11]]) * e ** 3; g = (((1 - f) * q[:, i] + f * q[:, i + 1]) * w).sum(1) / w.sum(1); o[:, j] = np.interp(x, r, g)
    return o


def table(file, T, key, law, var, nz):
    t = {k: T["%s_%s" % (key, k)] for k in ("r", "e", "J0", "H0", "K0", "ka", "ks")}; dr = 80. / nz; c = (np.arange(nz) + .5) * dr; b = (np.arange(nz) + 1.) * dr; one = np.zeros((nz, NG))
    J, K = t["J0"], t["K0"]; chi = var in "CBNX"; phi = var in "PBNGQADTU" and law; m = dict(A="now_", D="each_", T="two_", U="own_").get(var, ""); f = p = q = one
    if law and var in "CB": J = J + SP ** 2 * T["%s_J2_%d" % (key, law)]; K = K + SP ** 2 * T["%s_K2_%d" % (key, law)]
    if phi:
        g = lambda n, d: SP * grouped(t, T["%s_%s%s%d" % (key, m, n, law)], t[d], c)
        f, p, q = g("Fphi", "J0"), g("Prphi", "J0"), g("Qrrphi", "J0")
        if var == "G": w = t["e"] ** 4; f = SP * np.interp(c, t["r"], T["%s_Fphi%d" % (key, law)] @ w / (t["J0"] @ w))[:, None] + one
        if var == "Q": q = p * grouped(t, t["H0"], t["J0"], c)
    np.savetxt(file, np.hstack([grouped(t, K, J, c), grouped(t, K, J, b), f, p, q]), fmt="%.9e", header="%d %d" % (chi, bool(phi)), comments="")


def cases(nz, var):
    return [(ex, tau, l, v, nz) for ex in "02" for tau in ("1", "0.25", "4") for l, vs in ((0, "MX"), (1, var), (2, var), (3, var)) for v in vs]


def star(E, rot, norot, var="MCPBADTU"):
    T = dict(np.load(E + "_tables.npz")); T.update(np.load(E + "_T.npz")); k = "9_1_"; t = {n: T[k + n] for n in ("r", "e", "J0", "H0", "K0")}; L = open(rot).read().split("\n"); lo, hi = (np.array(x.split(), float) for x in L[2:4]); Z = np.array([x.split()[:3] for x in L[4:] if x], float)
    c, b, a = Z[:, 2], Z[:, 1], np.append(lo, hi[-1]); one = np.zeros((len(c), len(lo))); x = json.load(open(E + ".json"))["9_1"]["value"]; os.makedirs(D + "star", exist_ok=True); S = float(os.environ.get("STAR_SCALE", 1)); tag = D + "star/%s_g%d_x%g_" % (os.path.basename(E), len(lo), S)
    w = [l.split() for l in L[4:] if l]; [l.__setitem__(6, "%.10e" % (S * float(l[6]))) for l in w]; rot = tag + "rot.txt"; open(rot, "w").write("\n".join(L[:4] + [" ".join(l) for l in w]) + "\n")
    def go(c_):
        r, v = c_; J, K = t["J0"], t["K0"]; m = dict(A="now_", D="each_", T="two_", U="own_").get(v, ""); f = p = q = one
        if r and v in "CB": J = J + S ** 2 * T[k + "J2_9"]; K = K + S ** 2 * T[k + "K2_9"]
        if r and v in "PBADTU": f, p, q = (S * grouped(t, T["%s%s%s9" % (k, m, n)], t["J0"], c, a) for n in ("Fphi", "Prphi", "Qrrphi"))
        i = tag + "in_%d%s" % c_; np.savetxt(i, np.hstack([grouped(t, K, J, c, a), grouped(t, K, J, b, a), f, p, q]), fmt="%.9e", header="%d %d" % (v in "CBX", bool(r) and v in "PBADTU"), comments="")
        y = subprocess.run([D + "test_sphere", "9", "0", "6000", "2", "1"], capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="4", OMP_PROC_BIND="false", STAR_PROFILE=rot if r else norot, STAR_SPECIES=os.environ.get("STAR_SPECIES", "0"), STAR_R="140", HOOK_FILE="" if v == "M" else i, SPHERE_FLOOR=os.environ.get("SPHERE_FLOOR", "0"))).stdout
        open(tag + "out_%d%s" % c_, "w").write(y); y = [l for l in y.split("\n") if l.startswith("{")]
        if not y: return np.full(3, np.nan)
        y = json.loads(re.sub(r"(\d)\.([,}])", r"\1.0\2", y[0])); return np.array([y["energy"], y["mean"], y["J"]])
    C = [(0, "M"), (0, "X")] + [(1, v) for v in var]
    with ThreadPoolExecutor(max(1, int(os.environ.get("SLURM_CPUS_PER_TASK", 4)) // 4)) as p: R = dict(zip(C, p.map(go, C)))
    x = np.array(x) * [1, 1, S, S * S, S * S]; print("star, %d groups, vphi x %g, exact: change of L %.3f%%, mean %.3f%%.  no rotation, M1 / exact: L %.4f mean %.4f; exact Eddington factor %.4f %.4f" % (len(lo), S, 100 * x[3], 100 * x[4], *(R[0, v][i] / (x[1], x[1] / x[0])[i] for v in "MX" for i in (0, 1))))
    for v in var: q = 100 * (R[1, v] / R[0, "X" if v in "CB" else "M"] - 1)[:2]; print("  %s  L %.3f  mean %.3f   over exact %.3f %.3f" % (v, *q, *(q / 100 / x[3:5])))


name = lambda c: "%s_%s_%d_%s_%d" % c
def run(E, nz, var="MCPBNGQATU"):
    n = int(os.environ.get("SLURM_CPUS_PER_TASK", 4)); C = cases(nz, var); T = {}
    for d in "in", "out": os.makedirs(D + d, exist_ok=True)
    for ex in "02": z = np.load(E + ex + "_tables.npz"); T[ex] = {k: z[k] for k in z.files}
    if set(var) & set("ADTU"):
        for ex in "02": z = np.load(E + ex + "_T.npz"); T[ex].update({k: z[k] for k in z.files})
    def one(c):
        ex, tau, l, v, nz = c; o = D + "out/" + name(c); i = D + "in/" + name(c)
        if os.path.exists(o) and "mean energy" in open(o).read(): return
        if v != "M": table(i, T[ex], "%s_%s" % (ex, tau), l, v, nz)
        r = subprocess.run([D + "test_sphere", str(max(l, 1)), str(SP if l else 0), ex, "2", str(nz)], capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="2", OMP_PROC_BIND="false", SPHERE_TAU=tau, HOOK_FILE="" if v == "M" else i))
        open(o, "w").write(r.stdout + r.stderr)
    with ThreadPoolExecutor(max(1, n // 2)) as p: list(p.map(one, C))


def read(c):
    x = open(D + "out/" + name(c)).read(); f = lambda k: float(re.search(k + r"\s+(\S+)", x).group(1)); return np.array([f("energy"), f("mean energy")]) if "mean energy" in x else np.full(2, np.nan)


def show(E, nz, var="MCPBNGQATU"):
    print("change of luminosity | mean energy, over speed^2, relative to the exact one. zones", nz, "\nopacity tau law  exact      " + "  ".join("%-11s" % v for v in var))
    for ex in "02":
        X = json.load(open(E + ex + ".json"))
        for tau in "1", "0.25", "4":
            x = X["%s_%s" % (ex, tau)]["value"]; z = {v: read((ex, tau, 0, v, nz)) for v in "MX"}; print("e^%s x %-4s no rotation: M1 / exact L %.4f mean %.4f; with exact Eddington factor %.4f %.4f" % (ex, tau, z["M"][0] / x[1], z["M"][1] / x[1] * x[0], z["X"][0] / x[1], z["X"][1] / x[1] * x[0]))
            for l in 1, 2, 3:
                q = np.array(x[3 * l:3 * l + 2]); print("e^%s x %-4s %d %.3f %.3f " % (ex, tau, l, *q), "  ".join("%.3f %.3f" % tuple((read((ex, tau, l, v, nz)) / z["X" if v in "CBN" else "M"] - 1) / SP ** 2 / q) for v in var))


if __name__ == "__main__":
    a = sys.argv[2]; nz, v = (int(sys.argv[4]) if len(sys.argv) > 4 else 160, sys.argv[5] if len(sys.argv) > 5 else "MCPBNGQATU") if a != "star" else (0, "")
    build() if a == "build" else star(*sys.argv[3:6]) if a == "star" else run(sys.argv[3], nz, v) if a == "run" else show(sys.argv[3], nz, v)
