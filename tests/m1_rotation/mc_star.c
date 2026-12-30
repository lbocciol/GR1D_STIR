// Monte Carlo of neutrinos in a frozen, rotating star, 3D directions, continuous energies, no moments. Input from profile_from_dump.py.
//   mc_star PROFILE SPECIES N [R_IN [SEED]]        SPECIES 0 nue, 1 anue, 2 nux
// The gas moves with v (radial) and vphi sin(theta), both seen by the static observers of the metric -alpha^2 dt^2 + X^2 dr^2 + r^2 dOmega^2.
// Inside a zone alpha, X, v, vphi/r, T and the opacities are constant (finer zones: --zones of profile_from_dump.py). Absorption and isotropic
// elastic scattering in the gas frame, opacities log-log in energy between the group centres of the PROFILE. At a zone border the energy
// changes as 1/alpha and r sin(angle)/alpha stays the same: redshift and bending. Neutrinos that go below R_IN (km) are lost.
// Environment: MC_NOBEND=1 no bending, as in ../kompaneets/montecarlo/mc_nux.c. MC_EQUIL=r: test of equilibrium, needs constant opacity and T: the
// gas has T gamma(r sin(theta)) (MC_EQUIL_T=1: just T), printed is the net number, energy and angular momentum through r over the number that crosses.
// Output, one line of JSON: number, energy at infinity, J per coordinate time (4 pi and per steradian as in M1), mean energy at the outer edge,
// with statistical errors from 64 batches; energy and mean energy for 5 bins in |cos| of the direction of flight, 0 = equator.
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
#define NB 64
#define NA 5
#define MG 100
#define NE 512                       // table in ln(energy) of the opacities
#define NS 48                        // emission bins in ln(energy)
#define E0 0.05
#define E1 1500.
#define S1 600.
typedef struct { uint64_t s[4]; } rng;
static inline uint64_t rotl(uint64_t x,int k){ return (x<<k)|(x>>(64-k)); }
static inline double U(rng*g){ uint64_t*s=g->s,r=s[0]+s[3],t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45); return ((r>>11)+0.5)*0x1.0p-53; }
static void seed(rng*g,uint64_t z){ for(int i=0;i<4;i++){ z+=0x9e3779b97f4a7c15ull; uint64_t x=z; x=(x^(x>>30))*0xbf58476d1ce4e5b9ull; x=(x^(x>>27))*0x94d049bb133111ebull; g->s[i]=x^(x>>31);} }
typedef struct { double r0,r1,rc,al,X,v,om,T,eta,dm; } zone;
static zone*Z; static int nz,ng,ns,z0; static double leg[MG];
static float (*la)[NE+1],(*lt)[NE+1],*km; // ln ka, ln(ka+ks) on the grid; km[z][b]: bound of the opacity per path length for energies in bin b
static double hb; static double *Sz; static double (*P)[NS],(*S)[NS],*cP; static int nc;
static double lin(const double*l,double x){ int j=0; while(j<ng-2&&x>leg[j+1])j++; return l[j]+(l[j+1]-l[j])*(x-leg[j])/(leg[j+1]-leg[j]); }
static inline double occ(const zone*z,double e){ double x=e/z->T-z->eta; return x>600?0:1/(exp(x)+1); }
static double (*lk)[2][MG];
static double fem(int z,double e){ return exp(lin(lk[z][0],log(e)))*e*e*occ(Z+z,e)/1e4; }         // number per energy
static int bend=1; static double req=0; static int eqT=0;
typedef struct { double n,e,j,a[2*NA],nn,ne,nj,cr; } tal;
// follows one particle; returns 1 if it escapes, with w e_infinity in *wo
static int follow(rng*g,int z,double r,const double*rh0,double e,double w,tal*t,double*wo,long*ncol){
  double rh[3]={rh0[0],rh0[1],rh0[2]},th[3],mu; int fresh=1; double eg=e;
  for(;;){ const zone*q=Z+z;
    if(fresh){ // isotropic in the gas frame with energy eg: boost with (v, b) along (r, phi)
      double R=sqrt(rh[0]*rh[0]+rh[1]*rh[1]),b=q->om*r*R,G=1/sqrt(1-q->v*q->v-b*b),n1=2*U(g)-1,s=sqrt(1-n1*n1),f=2*M_PI*U(g),n2=s*cos(f),n3=s*sin(f);
      double vn=q->v*n1+b*n2,E=G*eg*(1+vn),k=eg*(G*G/(G+1)*vn+G),pr=eg*n1+k*q->v,pf=eg*n2+k*b,pt=eg*n3,pp=sqrt(pf*pf+pt*pt);
      double fx=R>1e-12?-rh[1]/R:0,fy=R>1e-12?rh[0]/R:1; // phi, and theta = phi x r
      double tx=fy*rh[2],ty=-fx*rh[2],tz=fx*rh[1]-fy*rh[0]; pf/=pp; pt/=pp;
      th[0]=pf*fx+pt*tx; th[1]=pf*fy+pt*ty; th[2]=pt*tz; e=E; mu=pr/E; if(mu>1)mu=1; if(mu<-1)mu=-1; fresh=0; }
    double x=(log(e)-log(E0))/hb; int ib=(int)x; if(ib<0)ib=0; if(ib>=NE)ib=NE-1;
    double kb=km[(long)z*NE+ib],s2=1-mu*mu,c2=r*r*s2,ro=q->r1,ri=q->r0,b=r*mu,db=-b+sqrt(fmax(0,ro*ro-c2)); int out=1;
    if(mu<0&&c2<ri*ri){ db=-b-sqrt(ri*ri-c2); out=0; }
    double dc=-log(U(g))/(kb*q->X),d=dc<db?dc:db,sn=sqrt(fmax(0,s2)),rn=sqrt(fmax(1e-20,r*r+d*d+2*b*d));
    double psi=q->X*atan2(d*sn,r+b/r*d),cs=cos(psi),si=sin(psi); // the angle in the plane grows X times faster than in flat space
    for(int i=0;i<3;i++){ double h=cs*rh[i]+si*th[i]; th[i]=cs*th[i]-si*rh[i]; rh[i]=h; }
    if(req>0&&(r-req)*(rn-req)<0){ double R=sqrt(rh[0]*rh[0]+rh[1]*rh[1]),sg=rn>r?w:-w; t->nn+=sg; t->ne+=sg*e; t->nj+=sg*e*r*sn*(R>0?(-rh[1]*th[0]+rh[0]*th[1]):0); t->cr+=w; }
    mu=(b+d)/rn; if(mu>1)mu=1; if(mu<-1)mu=-1;
    if(dc>=db){ int zn=out?z+1:z-1; r=out?ro:ri; mu=(out?1:-1)*sqrt(fmax(0,1-c2/(r*r)));
      if(zn<z0) return 0;
      if(zn>=nz){ double sf=sqrt(fmax(0,1-mu*mu)),nzz=rh[2]*mu+th[2]*sf; int k=(int)(fabs(nzz)*NA); if(k>=NA)k=NA-1; t->n+=w; t->e+=w*e*q->al; t->j+=w*e*r*sf*(rh[0]*th[1]-rh[1]*th[0]); t->a[k]+=w; t->a[NA+k]+=w*e; *wo=w*e; return 1; }
      double f=Z[zn].al/q->al; if(bend){ double sg=mu<0?-1:1,sp=sqrt(fmax(0,1-mu*mu))*f; if(sp>=1){ mu=-mu; continue; } mu=sg*sqrt(1-sp*sp); }
      e/=f; z=zn; continue; }
    r=rn<ri?ri:rn>ro?ro:rn; (*ncol)++;
    double R2=rh[0]*rh[0]+rh[1]*rh[1],bf=q->om*r; // b n_phi = om r sin(lat) n_phi
    double D=(1-q->v*mu-bf*sqrt(fmax(0,1-mu*mu))*(rh[0]*th[1]-rh[1]*th[0]))/sqrt(1-q->v*q->v-bf*bf*R2); eg=e*D;
    double y=(log(eg)-log(E0))/hb; int i=(int)y; if(i<0)i=0; if(i>=NE)i=NE-1; y-=i; if(y<0)y=0; if(y>1)y=1;
    double kt=exp(lt[z][i]+(lt[z][i+1]-lt[z][i])*y)*D,u=U(g)*kb; if(kt>kb*1.0001){ fprintf(stderr,"bound too small %g %g zone %d e %g\n",kt,kb,z,e); exit(1); }
    if(u>=kt) continue;
    double ka=exp(la[z][i]+(la[z][i+1]-la[z][i])*y)*D; if(u<ka) return 0;
    double nm=1/sqrt(R2+rh[2]*rh[2]); for(int k=0;k<3;k++)rh[k]*=nm; fresh=1; } }
int main(int c,char**v){
  int sp=atoi(v[2]); long N=atof(v[3]); double rin=c>4?atof(v[4]):0; uint64_t sd=c>5?atol(v[5]):1; if(getenv("MC_NOBEND"))bend=0; if(getenv("MC_EQUIL"))req=atof(getenv("MC_EQUIL")); if(getenv("MC_EQUIL_T"))eqT=1;
  FILE*f=fopen(v[1],"r"); double d; if(!f||fscanf(f,"%d %d %d",&nz,&ng,&ns)!=3||sp>=ns||ng>MG) return 2;
  for(int i=0;i<3*ng;i++){ if(fscanf(f,"%lf",&d)!=1)return 2; if(i<ng)leg[i]=log(d); }
  Z=calloc(nz,sizeof*Z); lk=calloc(nz,sizeof*lk); la=malloc(nz*sizeof*la); lt=malloc(nz*sizeof*lt); km=malloc(sizeof(float)*nz*NE); P=calloc(nz,sizeof*P); S=calloc(nz,sizeof*S); hb=log(E1/E0)/NE;
  int nr=10+ns+4*ns*ng; double*q=malloc(nr*sizeof*q);
  for(int z=0;z<nz;z++){ for(int i=0;i<nr;i++) if(fscanf(f,"%lf",q+i)!=1) return 2;
    Z[z]=(zone){q[0],q[1],q[2],q[3],q[4],q[5],q[6]/q[2],q[7],q[10+sp],0}; for(int k=0;k<2;k++)for(int j=0;j<ng;j++)lk[z][k][j]=log(fmax(q[10+ns+(k*ns+sp)*ng+j],1e-40)); }
  while(z0<nz&&Z[z0].r1<=rin)z0++;
  #pragma omp parallel for
  for(int z=0;z<nz;z++){ zone*q=Z+z; double b=sqrt(q->v*q->v+pow(q->om*q->r1,2)),dm=(1+b)/sqrt(1-b*b); q->dm=dm;
    for(int i=0;i<=NE;i++){ double x=log(E0)+i*hb,a=lin(lk[z][0],x),s=lin(lk[z][1],x); la[z][i]=a; lt[z][i]=log(exp(a)+exp(s)); }
    int m=(int)ceil(log(dm)/hb)+1; for(int i=0;i<NE;i++){ double mx=-1e30; for(int k=i-m;k<=i+1+m;k++){ int kk=k<0?0:k>NE?NE:k; if(lt[z][kk]>mx)mx=lt[z][kk]; } km[(long)z*NE+i]=exp(mx)*dm*1.00001; }
    if(z>=z0) for(int k=0;k<NS;k++){ double h=log(S1/E0)/NS,s=0; for(int i=0;i<40;i++){ double e=E0*exp((k+(i+.5)/40)*h); s+=fem(z,e)*e*h/40; }
      S[z][k]=s*4*M_PI*4*M_PI/3*(pow(q->r1,3)-pow(q->r0,3))*q->X*q->al; } }
  double hs=log(S1/E0)/NS,tot=0; nc=(nz-z0)*NS; cP=malloc((nc+1)*sizeof*cP); for(int z=z0;z<nz;z++)for(int k=0;k<NS;k++)tot+=S[z][k];
  // a pilot run finds where the neutrinos come from that escape; then emission is sampled there more often
  double (*V)[NS]=calloc(nz,sizeof*V),(*M)[NS]=calloc(nz,sizeof*M); static tal B[NB]; long nc2=0;
  for(int pass=0;pass<2;pass++){ long n=pass?N:(N/20>4000000?N/20:N<4000000?N:4000000); double sP=0;
    if(!pass){ for(int z=z0;z<nz;z++)for(int k=0;k<NS;k++)P[z][k]=S[z][k]>1e-14*tot; }
    else { for(int z=z0;z<nz;z++)for(int k=0;k<NS;k++){ double a=0,b=0; for(int i=-3;i<=3;i++)for(int j=-1;j<=1;j++){ int y=z+i,l=k+j; if(y<z0||y>=nz||l<0||l>=NS)continue; double g=S[z][k]/fmax(S[y][l],1e-300); if(M[y][l]>0){ a+=V[y][l]*g*g*M[y][l]; b+=M[y][l]; } } P[z][k]=S[z][k]>1e-14*tot?sqrt(a/fmax(b,1)):0; } }
    if(req>0) for(int z=z0;z<nz;z++)for(int k=0;k<NS;k++)P[z][k]=S[z][k];
    for(int z=z0;z<nz;z++)for(int k=0;k<NS;k++)sP+=P[z][k]; long na=0; for(int z=z0;z<nz;z++)for(int k=0;k<NS;k++)na+=S[z][k]>1e-14*tot;
    cP[0]=0; for(int i=0;i<nc;i++){ int z=z0+i/NS,k=i%NS; if(pass&&req==0) P[z][k]=0.93*P[z][k]/sP+(S[z][k]>1e-14*tot?0.07/na:0); else P[z][k]/=sP; cP[i+1]=cP[i]+P[z][k]; }
    memset(B,0,sizeof B); nc2=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:nc2)
    for(int ib=0;ib<NB*16;ib++){ rng g; seed(&g,sd*1000003ull+ib*7919ull+pass*77777ull); tal t={0}; double (*Vl)[NS]=0,(*Ml)[NS]=0; if(!pass){ Vl=calloc(nz,sizeof*Vl); Ml=calloc(nz,sizeof*Ml); }
      for(long m=0;m<n/NB/16;m++){ double u=U(&g)*cP[nc]; int lo=0,hi=nc; while(hi-lo>1){ int k=(lo+hi)/2; if(cP[k]<=u)lo=k; else hi=k; } int z=z0+lo/NS,k=lo%NS; const zone*q=Z+z;
        double e=E0*exp((k+U(&g))*hs),a=pow(q->r0,3),r=cbrt(a+(pow(q->r1,3)-a)*U(&g)),ct=2*U(&g)-1,st=sqrt(1-ct*ct),ph=2*M_PI*U(&g),rh[3]={st*cos(ph),st*sin(ph),ct},wo=0;
        double w=fem(z,e)*e*hs*4*M_PI*4*M_PI/3*(pow(q->r1,3)-a)*q->X*q->al/P[z][k];
        if(req>0&&!eqT){ double G=1/sqrt(1-pow(q->om*r*st,2)); e*=G; w*=G*G*G; }
        follow(&g,z,r,rh,e,w,&t,&wo,&nc2); if(!pass){ Vl[z][k]+=wo*wo; Ml[z][k]+=1; } }
      #pragma omp critical
      { double*a=(double*)&B[ib/16],*b=(double*)&t; for(size_t i=0;i<sizeof(tal)/8;i++)a[i]+=b[i]; if(!pass)for(int z=0;z<nz;z++)for(int k=0;k<NS;k++){ V[z][k]+=Vl[z][k]; M[z][k]+=Ml[z][k]; } } free(Vl); free(Ml); }
    if(!pass) for(int z=0;z<nz;z++)for(int k=0;k<NS;k++) if(M[z][k]>0) V[z][k]/=M[z][k]; // mean square with the weights 1/P of the pilot ...
    if(!pass) for(int z=0;z<nz;z++)for(int k=0;k<NS;k++) V[z][k]*=P[z][k]*P[z][k]; }  // ... and without
  N=N/NB/16*16; // per batch
  tal m={0}; double*a=(double*)&m; int nt=sizeof(tal)/8; for(int i=0;i<NB;i++)for(int k=0;k<nt;k++){ ((double*)&B[i])[k]/=N; a[k]+=((double*)&B[i])[k]/NB; }
  double E[8]={0}; for(int i=0;i<NB;i++){ tal*b=B+i; E[0]+=pow(b->n-m.n,2); E[1]+=pow(b->e-m.e,2); E[2]+=pow(b->j-m.j,2); E[3]+=pow(b->e/b->n-m.e/m.n,2); E[4]+=pow(b->nn-m.nn,2); E[5]+=pow(b->ne-m.ne,2); E[6]+=pow(b->nj-m.nj,2); } for(int k=0;k<8;k++)E[k]=sqrt(E[k]/NB/(NB-1));
  if(req>0){ printf("{\"net number\":[%.3e,%.1e],\"net energy\":[%.3e,%.1e],\"net J\":[%.3e,%.1e],\"crossings\":%.5e}\n",m.nn/m.cr,E[4]/m.cr,m.ne/m.cr,E[5]/m.cr,m.nj/m.cr,E[6]/m.cr,m.cr); return 0; }
  double ao=Z[nz-1].al; printf("{\"profile\":\"%s\",\"species\":%d,\"r_in\":%g,\"N\":%ld,\"number\":[%.7e,%.1e],\"energy\":[%.7e,%.1e],\"J\":[%.7e,%.1e],\"mean\":[%.7f,%.1e]",v[1],sp,rin,N*NB,m.n,E[0],m.e,E[1],m.j,E[2],m.e/m.n/ao,E[3]/ao);
  printf(",\"angle_energy\":["); for(int k=0;k<NA;k++)printf("%s%.6e",k?",":"",m.a[NA+k]*NA*ao); printf("],\"angle_mean\":["); for(int k=0;k<NA;k++)printf("%s%.5f",k?",":"",m.a[NA+k]/m.a[k]); printf("],\"collisions\":%.1f}\n",(double)nc2/N/NB);
}
