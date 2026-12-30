// Rotating sphere, Monte Carlo in the lab frame and in 3D: no moments, no closure, no rotating observer, no grid in space or energy.
// Emission and absorption mostly at r < 12, isotropic scattering out to r ~ 25, both isotropic in the gas frame, both present (weakly) out to
// r = 36 as in M1. vphi = Omega(r) r sin(theta).
//   mc_sphere LAW SPEED EXPONENT TAU N [SEED]      EXPONENT: opacity ~ energy^EXPONENT, TAU: factor on the opacity, N: number of particles
// Prints one line of JSON: number, energy, J (angular momentum), mean energy per time, each with its statistical error from 64
// independent batches, the energy that escapes from emission at r < 20, and per bin of |cos(theta)| of the direction of flight (0 = equator)
// the energy and mean energy.
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>
#include "sphere_setup.h"
#define NB 64
#define NC 20000
#define NA 5
typedef struct { uint64_t s[4]; } rng;
static inline uint64_t rotl(uint64_t x,int k){ return (x<<k)|(x>>(64-k)); }
static inline double U(rng*g){ uint64_t*s=g->s,r=s[0]+s[3],t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45); return ((r>>11)+0.5)*0x1.0p-53; }
static void seed(rng*g,uint64_t z){ for(int i=0;i<4;i++){ z+=0x9e3779b97f4a7c15ull; uint64_t x=z; x=(x^(x>>30))*0xbf58476d1ce4e5b9ull; x=(x^(x>>27))*0x94d049bb133111ebull; g->s[i]=x^(x>>31);} }
#define NS 36                                     // shells of width 1 with their own bound on the opacity
static double cdf[NC+1],kb0[NS],dm[NS];
int main(int c,char**v){
  int law=atoi(v[1]); double sp=atof(v[2]),ex=atof(v[3]); tau_=atof(v[4]); long N=atol(v[5]); uint64_t sd=c>6?atol(v[6]):1;
  // emission: number per time 4 pi int kappa_a B/eps dV de. In radius from a table, in energy from e^(2+ex)/(exp(e/T)+1)
  for(int i=0;i<NC;i++){ double r=(i+.5)*RSCAT/NC; cdf[i+1]=cdf[i]+kabs_(r,E0,ex)*4*M_PI*r*r*RSCAT/NC; }
  double se=0; int ne=200000; for(int i=0;i<ne;i++){ double e=(i+.5)*EMAX/ne; se+=pow(e/E0,ex)*planck_(e)/e*EMAX/ne; }
  double src=4*M_PI*cdf[NC]*se;
  for(int i=0;i<NS;i++){ kb0[i]=(kabs_(i,E0,ex)+kscat_(i,E0,ex))*(1+1e-12); double b=0; for(int k=0;k<=50;k++) b=fmax(b,omega_(law,sp,i+k/50.)*(i+k/50.)); b=fmin(b*1.002,.999); dm[i]=(1+b)/sqrt(1-b*b); }
  static double B[NB][6+2*NA];
  #pragma omp parallel for schedule(dynamic,1)
  for(int ib=0;ib<NB;ib++){ rng g; seed(&g,sd*1000003ull+ib*7919ull); double*S=B[ib]; long nb=N/NB;
    for(long n=0;n<nb;n++){
      double z=U(&g)*cdf[NC]; int lo=0,hi=NC; while(hi-lo>1){ int m=(lo+hi)/2; if(cdf[m]<=z)lo=m; else hi=m; }
      double r=(lo+(z-cdf[lo])/(cdf[lo+1]-cdf[lo]))*RSCAT/NC,e,r0=r;
      do{ do{ double p=U(&g)*U(&g)*U(&g); for(int k=0;k<(int)ex;k++) p*=U(&g); e=-TB*log(p); }while(e>=EMAX); }while(U(&g)*(1+exp(-e/TB))>1);
      double ct=2*U(&g)-1,st=sqrt(1-ct*ct),ph=2*M_PI*U(&g),x[3]={r*st*cos(ph),r*st*sin(ph),r*ct},d[3]; int fresh=1;
      for(;;){
        if(fresh){ // new direction isotropic in the gas frame, energy e there; boost along phi
          double R=hypot(x[0],x[1]),b=omega_(law,sp,r)*R,ga=1/sqrt(1-b*b),m=2*U(&g)-1,q=sqrt(1-m*m),f=2*M_PI*U(&g);
          double np=q*cos(f),n1=q*sin(f),E=ga*e*(1+b*np),pp=ga*(np+b)*e/E,p1=n1*e/E,p2=m*e/E,cx=R>0?-x[1]/R:0,cy=R>0?x[0]/R:1;
          d[0]=pp*cx+p1*cy; d[1]=pp*cy-p1*cx; d[2]=p2; e=E; fresh=0; }
        double bq=x[0]*d[0]+x[1]*d[1]+x[2]*d[2],pm=fmax(r*r-bq*bq,0);
        int is=(int)r; if(is>=NS) is=NS-1;
        if(r>=RSCAT*(1-1e-12)&&bq>=0){ // out
          double Lz=e*(x[0]*d[1]-x[1]*d[0]),a=fabs(d[2]); int k=(int)(a*NA); if(k>=NA)k=NA-1; S[0]+=1;S[1]+=e;S[2]+=Lz; if(r0<20)S[3]+=e; S[6+k]+=1; S[6+NA+k]+=e; break; }
        // distance to the borders of this shell
        double r2=(is+1.)*(is+1.),r1=is*1.,l=-bq+sqrt(fmax(r2-pm,0)); int nx=is+1; if(bq<0&&pm<r1*r1){ l=-bq-sqrt(r1*r1-pm); nx=is-1; }
        double kb=kb0[is]*dm[is]*(ex>0?pow(dm[is],ex)*pow(e/E0,ex):1),s=-log(U(&g))/kb;
        if(s>=l){ for(int i=0;i<3;i++)x[i]+=l*d[i]; double rn=nx>is?is+1.:r1,f=rn/sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]); if(rn>0)for(int i=0;i<3;i++)x[i]*=f;
          r=nx>is?rn*(1+1e-13):rn*(1-1e-13); if(nx>is&&rn>=RSCAT) r=RSCAT; continue; }
        for(int i=0;i<3;i++)x[i]+=s*d[i]; r=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
        double R=hypot(x[0],x[1]),b=omega_(law,sp,r)*R,ga=1/sqrt(1-b*b),np=R>0?(-x[1]*d[0]+x[0]*d[1])/R:0,D=ga*(1-b*np),eg=e*D;
        double ka=kabs_(r,eg,ex)*D,ks=kscat_(r,eg,ex)*D,q=U(&g)*kb; if(ka+ks>kb*(1+1e-9)){fprintf(stderr,"bound too small %g %g r %g\n",ka+ks,kb,r);exit(1);}
        if(q<ka) break;
        if(q<ka+ks){ e=eg; fresh=1; }
      } } }
  double f=src/(N/NB),M[6+2*NA]={0},V[4]={0}; for(int i=0;i<NB;i++)for(int k=0;k<6+2*NA;k++)M[k]+=B[i][k]*f/NB;
  double me=M[1]/M[0]; for(int i=0;i<NB;i++){ for(int k=0;k<3;k++)V[k]+=pow(B[i][k]*f-M[k],2); V[3]+=pow(B[i][1]/B[i][0]-me,2); } for(int k=0;k<4;k++)V[k]=sqrt(V[k]/NB/(NB-1));
  printf("{\"law\":%d,\"speed\":%g,\"exponent\":%g,\"tau\":%g,\"N\":%ld,\"emitted\":%.8e,\"number\":[%.8e,%.2e],\"energy\":[%.8e,%.2e],\"J\":[%.8e,%.2e],\"mean\":[%.8f,%.2e],\"inner\":%.8e",law,sp,ex,tau_,N,src,M[0],V[0],M[1],V[1],M[2],V[2],me,V[3],M[3]);
  printf(",\"angle_energy\":["); for(int k=0;k<NA;k++)printf("%s%.6e",k?",":"",M[6+NA+k]*NA); printf("],\"angle_mean\":["); for(int k=0;k<NA;k++)printf("%s%.5f",k?",":"",M[6+NA+k]/M[6+k]); printf("]}\n");
}
