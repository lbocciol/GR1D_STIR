/* Monte Carlo transport of heavy-lepton neutrinos (or anue) through a frozen spherical background: an independent
 * check of the Kompaneets term in GR1D. No energy groups, no closure, no small-energy-transfer expansion.
 *
 * mc_nux zones.txt mode N niter [test] [nes]     mode 0 elastic (opacity of GR1D), 1 exact inelastic kernel on nucleons,
 *                                       2 rates and angles of 1, but no energy exchange
 * zones.txt from prepare.py. Emission and absorption: the effective absorption opacity of GR1D, emissivity
 * = kappa_a x Fermi-Dirac. The species is in the header of zones.txt: 3 = nux, four species together, mu = 0;
 * 2 = anue, with the chemical potential / T of each zone. Scattering on nucleons: Eqs. (1), (4) of Wang & Burrows 2020, sampled by
 * rejection; the angle and energy of every scattering are followed. Final-state blocking with the angle-
 * averaged f of the previous iteration, in the form that leaves elastic scattering linear.
 * nes = 1: scattering on electrons, sampled from their Fermi-Dirac distribution, massless, exact two-body
 * kinematics, final electron blocked, couplings averaged over nu and anti-nu: the process of NuLib's kernels.
 * Gravitational redshift between zones; path lengths scaled with X; no velocities. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#define PI 3.14159265358979
#define MN 939.0
#define C 2.99792458e10
#define HC (2*PI*1.97326966e-11)          /* MeV cm */
#define SIG0 1.124e-44                    /* cm^2 MeV^-2: 2 G^2/(3 pi c) */
#define NEB 80
#define MAXZ 700
#define MAXG 40
static const double A2 = 0.63615*0.63615, V2[2] = {0.25, 0.0374200*0.0374200};
static int nz, ng, mode; static double Mz[MAXZ];      /* bound of the factor returned by propose */
static double r0[MAXZ+1], T[MAXZ], nn[2][MAXZ], al[MAXZ], X[MAXZ], eg[MAXG], lka[MAXZ][MAXG], lks[MAXZ][MAXG], lkr[MAXZ][MAXG];
/* electrons: chemical potential / T, opacity / neutrino energy without blocking, distribution of e^3 f */
#define NQ 2048
#define ME 1.6                            /* bound of the blocking factors */
/* electron scattering, d sigma/dy ~ gy0 + gy2 (1-y)^2. nux: average over nu and anti-nu, both (gL^2+gR^2)/2 with
 * gL = -1/2+sin^2, gR = sin^2. anue: gR^2 and gL^2 with gL = 1/2+sin^2 */
static double gy0 = 0.06285, gy2 = 0.06285, gsp = 4, etan[MAXZ];
static int nes = 0; static double eta[MAXZ], ke1[MAXZ], xq[MAXZ][NQ+1], xtop[MAXZ];
static double fblk[MAXZ][NEB]; static const double E0 = 0.3, E1 = 400.;
typedef struct { uint64_t s[4]; } rng;
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64-k)); }
static inline double U(rng *g) { uint64_t *s = g->s, r = s[0]+s[3], t = s[1] << 17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45); return ((r >> 11)+0.5)*(1.0/9007199254740992.0); }
static void seed(rng *g, uint64_t z) { for (int i=0;i<4;i++) { z+=0x9e3779b97f4a7c15ULL; uint64_t x=z; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; g->s[i]=x^(x>>31);} }
static inline double gauss(rng *g) { return sqrt(-2*log(U(g)))*cos(2*PI*U(g)); }
static inline double interp(const double *l, double e) {   /* log-log between the group centres */
  double x = log(e); int j = 0; while (j < ng-2 && x > eg[j+1]) j++;
  return exp(l[j]+(l[j+1]-l[j])*(x-eg[j])/(eg[j+1]-eg[j])); }
static inline int ebin(double e) { int b = (int)(NEB*log(e/E0)/log(E1/E0)); return b < 0 ? 0 : b >= NEB ? NEB-1 : b; }
static inline double fd(double x) { return x > 600 ? 0 : 1/(exp(x)+1); }
/* total cross section at lowest order, per nucleon */
static inline double sigt(int i, double e) { return 1.5*SIG0*(V2[i]+3*A2)*e*e; }
/* propose a scattering; returns true/proposed rate (without blocking) */
static double propose(rng *g, int i, double e, double Tm, double *ep, double *mu) {
  double d = (V2[i]-A2)/(V2[i]+3*A2), m;
  do { m = 2*U(g)-1; } while (U(g)*(1+fabs(d)) > 1+d*m);
  /* nucleon with thermal velocity v along the momentum transfer: v = w/q - q/2m, solved for w. Then
   * S(q,w) dw = 2 pi n (dv/dw)^-1/q x N(v) dv, and the factor left over is smooth */
  double v = sqrt(Tm/MN)*gauss(g), k = 1+e*(1-m)/MN, wc = e*e*(1-m)/(MN*k), w = wc+sqrt(2*MN*wc)*v/k, q = 0, dv = 0;
  *mu = m;
  for (int it=0; it<40; it++) {
    if (w > e*(1-1e-9)) w = e*(1-1e-9);
    q = sqrt(w*w+2*e*(e-w)*(1-m)); if (q <= 0) return 0;
    dv = 1/q-(w/(q*q)+0.5/MN)*(w-e*(1-m))/q;
    double dw = (w/q-q/(2*MN)-v)/dv; if (dw < -0.5*e) dw = -0.5*e; if (dw > 0.5*e) dw = 0.5*e;
    w -= dw; if (fabs(dw) < 1e-11*e) break; if (it == 39) return 0; }
  double e2 = e-w; *ep = e2;
  if (e2 <= 1e-8*e) return 0;
  return e2*e2/(e*e)/(q*dv); }

static void electrons(int z) {              /* cumulative distribution of e^3 f on a grid in x = e/T */
  double s = 0; xtop[z] = fmax(eta[z],0)+35; xq[z][0] = 0;
  for (int q=0;q<NQ;q++) { for (int i=0;i<8;i++) { double x = (q+(i+0.5)/8)*xtop[z]/NQ; s += x*x*x*fd(x-eta[z])*xtop[z]/(8*NQ); } xq[z][q+1] = s; }
  for (int q=1;q<=NQ;q++) xq[z][q] /= s;
  /* sigma = G^2 s/pi (gy0+gy2/3), s = 2 E e (1-c), flux factor 1-c, <(1-c)^2> = 4/3 */
  double T3 = T[z]*T[z]*T[z]*T[z], ne = s*T3/(PI*PI*pow(1.97326966e-11,3));                /* n_e <e> */
  ke1[z] = 1.5*SIG0*gy0*(1+gy2/gy0*(1./3))*2*(4./3)*ne; }
/* neutrino e scatters on an electron of zone z: new energy and cosine; returns the electron blocking factor */
static double propose_e(rng *g, int z, double e, double *ep, double *mu) {
  double u = U(g); int lo = 0, up = NQ; while (up-lo > 1) { int m = (lo+up)/2; if (xq[z][m] <= u) lo = m; else up = m; }
  double el = T[z]*xtop[z]/NQ*(lo+(u-xq[z][lo])/(xq[z][up]-xq[z][lo]));
  double c = 1-2*cbrt(U(g)), ph = 2*PI*U(g), sn = sqrt(fmax(0,1-c*c));                       /* (1-c)^2 */
  if (c < -1) c = -1;
  double y; if (U(g) < 3*gy0/(3*gy0+gy2)) y = U(g); else y = 1-cbrt(U(g));                 /* y = (1-cos*)/2 */
  double Et = e+el, px = el*sn*cos(ph), py = el*sn*sin(ph), pz = e+el*c;                     /* total momentum, neutrino along z */
  double s = 2*e*el*(1-c); *ep = e; *mu = 1; if (s <= 1e-14*Et*Et) return 1-fd(el/T[z]-eta[z]);
  double w = sqrt(s), G = Et/w, bx = px/Et, by = py/Et, bz = pz/Et;
  /* neutrino in the centre-of-mass frame */
  double bk = bz*e, f = G*G/(G+1)*bk-G*e, kx = f*bx, ky = f*by, kz = e+f*bz, k = w/2;
  double n1[3] = {kx/k,ky/k,kz/k}, a[3], b[3], cs = 1-2*y, ss = 2*sqrt(y*(1-y)), p2 = 2*PI*U(g);
  double t[3] = {0,0,0}; t[fabs(n1[0]) < 0.6 ? 0 : 1] = 1;
  a[0] = n1[1]*t[2]-n1[2]*t[1]; a[1] = n1[2]*t[0]-n1[0]*t[2]; a[2] = n1[0]*t[1]-n1[1]*t[0];
  double an = sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]); for (int i=0;i<3;i++) a[i] /= an;
  b[0] = n1[1]*a[2]-n1[2]*a[1]; b[1] = n1[2]*a[0]-n1[0]*a[2]; b[2] = n1[0]*a[1]-n1[1]*a[0];
  double o[3]; for (int i=0;i<3;i++) o[i] = k*(cs*n1[i]+ss*(cos(p2)*a[i]+sin(p2)*b[i]));
  double bo = bx*o[0]+by*o[1]+bz*o[2]; *ep = G*(k+bo); double h = G*G/(G+1)*bo+G*k;
  *mu = (o[2]+h*bz)/(*ep); if (*mu > 1) *mu = 1; if (*mu < -1) *mu = -1;
  return 1-fd((Et-*ep)/T[z]-eta[z]); }

typedef struct { double N[MAXZ+1], E[MAXZ+1], tr[MAXZ][NEB], spec[NEB], esc[3], e2, clip, coll, heat[MAXZ]; } tally;

static void follow(rng *g, int z, double r, double mu, double e, double w, tally *t, int reflect) {
  for (;;) {
    double ka = interp(lka[z],e)*X[z], ke = interp(mode ? lkr[z] : lks[z],e)*X[z], kn[2] = {0,0};
    if (mode) for (int i=0;i<2;i++) kn[i] = nn[i][z]*sigt(i,e)*X[z]*Mz[z];
    double ks = nes ? ke1[z]*e*X[z]*ME : 0, kt = ka+ke+kn[0]+kn[1]+ks, dc = -log(U(g))/kt;
    double b = r*mu, c2 = r*r*(1-mu*mu), ro = r0[z+1], ri = r0[z], db; int out = 1;
    db = -b+sqrt(fmax(0,ro*ro-c2));
    if (mu < 0 && c2 < ri*ri) { double di = -b-sqrt(ri*ri-c2); if (di < db) { db = di; out = 0; } }
    double dd = dc < db ? dc : db, rn = sqrt(fmax(0,r*r+dd*dd+2*b*dd));
    t->tr[z][ebin(e)] += w*dd/al[z];
    if (dc >= db) {                                        /* zone boundary */
      mu = (b+dd)/rn; r = out ? ro : ri; mu = fmax(-1,fmin(1,mu));
      int zn = out ? z+1 : z-1;
      if (reflect && (zn >= nz || zn < 0)) { mu = -mu; continue; }
      double s = out ? 1 : -1; t->N[z+out] += s*w; t->E[z+out] += s*w*e*al[z];
      if (zn < 0) return;
      if (zn >= nz) { t->spec[ebin(e)] += w; t->esc[0] += w; t->esc[1] += w*e; t->esc[2] += w*w; t->e2 += w*e*e; return; }
      e *= al[z]/al[zn]; z = zn; continue; }
    mu = (b+dd)/fmax(rn,1e-30); r = rn < ri ? ri : rn > ro ? ro : rn;
    double u = U(g)*kt; t->coll += 1;
    if (u < ka) return;
    double ms;
    if (u < ka+ke) ms = 2*U(g)-1;                          /* transport opacity: isotropic */
    else if (u >= ka+ke+kn[0]+kn[1]) {
      double ep, p = propose_e(g,z,e,&ep,&ms); if (ep <= 0) continue;
      double x = (e-ep)/T[z]; p *= 1-0.5*fblk[z][ebin(ep)]*(1-exp(-(x < -50 ? -50 : x)));
      if (p > ME) t->clip += p/ME-1;
      if (U(g)*ME > p) continue;
      t->heat[z] += w*(e-ep)*al[z]; e = ep; }
    else {
      int i = u < ka+ke+kn[0] ? 0 : 1; double ep, p = propose(g,i,e,T[z],&ep,&ms);
      if (p <= 0) continue;
      double x = (e-ep)/T[z], fb = fblk[z][ebin(ep)]; if (mode == 1) p *= 1-0.5*fb*(1-exp(-(x < -50 ? -50 : x)));
      double M = Mz[z]; if (p > M) t->clip += p/M-1;
      if (U(g)*M > p) continue;   /* p > M: rate capped, must stay rare */
      if (mode == 1) { t->heat[z] += w*(e-ep)*al[z]; e = ep; } }
    double cp = cos(2*PI*U(g)); mu = mu*ms+sqrt(fmax(0,(1-mu*mu)*(1-ms*ms)))*cp;
    mu = fmax(-1,fmin(1,mu));
  } }

int main(int argc, char **argv) {
  mode = atoi(argv[2]); long N = atof(argv[3]); int niter = atoi(argv[4]), test = argc > 5 ? atoi(argv[5]) : 0; nes = argc > 6 ? atoi(argv[6]) : 0;
  int sp; FILE *f = fopen(argv[1],"r"); if (fscanf(f,"%d %d %d",&nz,&ng,&sp) != 3) return 2;
  if (sp == 2) { gsp = 1; gy0 = 0.23129*0.23129; gy2 = 0.73129*0.73129; } else if (sp != 3) return 2;
  for (int j=0;j<ng;j++) { if (fscanf(f,"%lf",&eg[j]) != 1) return 2; eg[j] = log(eg[j]); }
  for (int z=0;z<nz;z++) {
    if (fscanf(f,"%lf %lf %lf %lf %lf %lf %lf %lf %lf",&r0[z],&r0[z+1],&T[z],&nn[0][z],&nn[1][z],&al[z],&X[z],&eta[z],&etan[z]) != 9) return 2;
    electrons(z);
    /* generous: a bound of 1.2 (..)^2 loses 1e-4 of the collisions, all of them large energy gains, and leaves a closed
     * box 0.4% (T = 10 MeV) to 1.1% (20 MeV) too cold */
    Mz[z] = 3.6*pow(1+7*sqrt(T[z]/MN),2);
    double *a[3] = {lka[z],lks[z],lkr[z]};
    for (int k=0;k<3;k++) for (int j=0;j<ng;j++) { if (fscanf(f,"%lf",&a[k][j]) != 1) return 2; a[k][j] = log(fmax(a[k][j],1e-40)); } }
  fclose(f);

  if (test == 1) {        /* sampler: heating by a diluted Fermi-Dirac spectrum, setup of the paper (Table I), erg/g/s */
    double Tm[9] = {1,1,1,2,2,2,3,3,3}, Tn[9] = {3.5,4.5,5.5,3.5,4.5,5.5,3.5,4.5,5.5}, D = 1-sqrt(1-0.16), nt = 1e10/(MN*1.60217733e-6/C/C);
    for (int k=0;k<9;k++) { double s = 0, s2 = 0;
      #pragma omp parallel reduction(+:s,s2)
      { rng g; seed(&g,1000*k+omp_get_thread_num());
        #pragma omp for
        for (long n=0;n<N;n++) { int i = U(&g) < 0.8 ? 0 : 1; double e = 0, ep, mu; for (int q=0;q<5;q++) e -= Tn[k]*log(U(&g));   /* e^4 exp(-e/Tn) */
          double p = propose(&g,i,e,Tm[k],&ep,&mu), v = 0;
          if (p > 0) v = p*nt*sigt(i,e)*C*(1.55e-33*2/(3*PI*C)/SIG0)*(e-ep)*D*fd(e/Tn[k])*(1-D*fd(ep/Tn[k]))*exp(e/Tn[k])*24*pow(Tn[k],5)/(e*e);
          s += v; s2 += v*v; } }
      s /= N; s2 = sqrt((s2/N-s*s)/N); double u = 4*PI/(HC*HC*HC)*1.60217733e-6/1e10; printf("%.1f %.1f %.6e %.1e\n",Tm[k],Tn[k],s*u,s2*u); }
    return 0; }
  if (test == 2) {        /* opacity for momentum transfer of the exact kernel over its lowest order, no blocking */
    double Ts[4] = {4.3,7.5,10.8,18}; for (int k=0;k<4;k++) { printf("T %.1f:",Ts[k]); for (int j=0;j<ng;j++) { double s = 0, e = exp(eg[j]);
      #pragma omp parallel reduction(+:s)
      { rng g; seed(&g,77+omp_get_thread_num());
        #pragma omp for
        for (long n=0;n<N;n++) { double ep, mu, p = propose(&g,0,e,Ts[k],&ep,&mu); s += p*(1-mu*ep/e); } }
      double d = (V2[0]-A2)/(V2[0]+3*A2); printf(" %.4f",s/N/(1-d/3)); } printf("\n"); }
    return 0; }

  if (test == 4) {        /* electron scattering, no neutrino blocking: opacity, mean energy loss, 1-cos, for zones 0..nz-1 */
    double Es[6] = {3,8,15,25,40,60}; for (int z=0;z<nz;z++) for (int j=0;j<6;j++) { double s = 0, d = 0, m = 0, e = Es[j];
      #pragma omp parallel reduction(+:s,d,m)
      { rng g; seed(&g,99+omp_get_thread_num()+1000*z);
        #pragma omp for
        for (long n=0;n<N;n++) { double ep, mu, p = propose_e(&g,z,e,&ep,&mu); s += p; d += p*(e-ep); m += p*(1-mu); } }
      printf("%.3f %.3f %.1f %.5e %.5e %.5e\n",T[z],eta[z],e,ke1[z]*e*s/N,d/s,m/s); }
    return 0; }
  memset(fblk,0,sizeof fblk); int nt = omp_get_max_threads(); tally *th = malloc(nt*sizeof(tally));
  for (int it=1; it<=niter; it++) {
    memset(th,0,nt*sizeof(tally));
    #pragma omp parallel
    { rng g; seed(&g,(uint64_t)it*7919+104729*(omp_get_thread_num()+1)+(getenv("MCSEED") ? 1000003ULL*atol(getenv("MCSEED")) : 0)); tally *t = &th[omp_get_thread_num()];
      #pragma omp for schedule(dynamic,2000)
      for (long n=0;n<N;n++) {
        int z; double r, mu, w, e = 0, Tz;
        int surf = !test && U(&g) < 0.1; z = surf ? 0 : (int)(U(&g)*nz); if (z >= nz) z = nz-1; Tz = T[z];
        int kk = U(&g) < 0.5 ? 3 : 1; for (int q=0;q<kk;q++) e -= 1.15*Tz*log(U(&g));         /* mixture of e^2 exp and exp */
        double x = e/(1.15*Tz), pe = (0.5*0.5*x*x+0.5)*exp(-x)/(1.15*Tz);
        double occ = gsp*4*PI*C/(HC*HC*HC)*e*e*fd(e/Tz-etan[z])/pe*al[z];
        if (surf) { r = r0[0]; mu = sqrt(U(&g)); w = occ/4*4*PI*r*r/0.1; }
        else { double a = r0[z]*r0[z]*r0[z], b = r0[z+1]*r0[z+1]*r0[z+1]; r = cbrt(a+(b-a)*U(&g)); mu = 2*U(&g)-1;
          w = occ*interp(lka[z],e)*X[z]*4*PI/3*(b-a)*nz/(test ? 1 : 0.9); }
        follow(&g,z,r,mu,e,w/N,t,test == 3); } }
    for (int k=1;k<nt;k++) { double *a = (double*)&th[0], *b = (double*)&th[k]; for (size_t q=0;q<sizeof(tally)/sizeof(double);q++) a[q] += b[q]; }
    tally *t = &th[0]; double L = log(E1/E0)/NEB;
    for (int z=0;z<nz;z++) { double v = 4*PI/3*(pow(r0[z+1],3)-pow(r0[z],3)); for (int b=0;b<NEB;b++) {
      double a = E0*exp(b*L), c = E0*exp((b+1)*L); fblk[z][b] = fmin(1,t->tr[z][b]/C/v/(gsp*4*PI/(HC*HC*HC)*(c*c*c-a*a*a)/3)); } }
    printf("# iteration %d: Ndot %.5e /s  L %.5e erg/s  <E> %.4f  rmsE %.4f  (eff. packets %.2e)  collisions/packet %.1f  rate lost by the cap %.1e\n",it,t->esc[0],t->esc[1]*1.60217733e-6,t->esc[1]/t->esc[0],sqrt(t->e2/t->esc[0]),t->esc[0]*t->esc[0]/t->esc[2],t->coll/N,t->clip/t->coll);
    fflush(stdout);
    if (it == niter) { printf("# zone r_out[cm] T Ndot L[erg/s] (at infinity) heat[erg/s] n[cm^-3] <E>_density f(E bins)\n");
      for (int z=0;z<nz;z++) { double n = 0, en = 0, v = 4*PI/3*(pow(r0[z+1],3)-pow(r0[z],3)); for (int b=0;b<NEB;b++) { double e = E0*exp((b+0.5)*L); n += t->tr[z][b]; en += e*t->tr[z][b]; }
        printf("Z %d %.6e %.4f %.5e %.5e %.5e %.5e %.4f",z,r0[z+1],T[z],t->N[z+1],t->E[z+1]*1.60217733e-6,t->heat[z]*1.60217733e-6,n/C/v,en/n); for (int b=0;b<NEB;b++) printf(" %.3e",fblk[z][b]); printf("\n"); }
      printf("S"); for (int b=0;b<NEB;b++) printf(" %.4e",t->spec[b]); printf("\n"); } }
  return 0; }
