// the problem, shared by mc_sphere.c and test_sphere.F90
#define KA 0.15
#define KS 0.5
#define TB 5.0
#define E0 15.0
#define EMAX 200.0
#define RSCAT 36.0
static double tau_ = 1;                                        // factor on both opacities
double kabs_(double r,double e,double ex){ return r<RSCAT?tau_*KA*pow(e/E0,ex)/(1+pow(r/12.,12)):0; }
double kscat_(double r,double e,double ex){ return r<RSCAT?tau_*KS*pow(e/E0,ex)/(1+pow(r/25.,12)):0; }
double planck_(double e){ return e*e*e/(exp(e/TB)+1)/1e4; }
// sp: largest speed at the equator (about). 1 rigid, 2 constant j outside 8, 3 fast layer around a slow core; no rotation far outside
double omega_(int law,double sp,double r){
  double cut=exp(-pow(r/45.,8));
  if(law==1) return sp/30.*exp(-pow(r/36.,6))*cut*1.18;
  if(law==2) return sp*2/8./(1+r*r/64.)*cut;
  if(law==3) return sp/18.*(0.15+exp(-pow((r-18)/5.,2)))*cut/1.15;
  return 0; }
void settau_f_(double*t){tau_=*t;}
double kabs_f_(double*r,double*e,double*x){return kabs_(*r,*e,*x);} double kscat_f_(double*r,double*e,double*x){return kscat_(*r,*e,*x);}
double planck_f_(double*e){return planck_(*e);} double omega_f_(int*l,double*s,double*r){return omega_(*l,*s,*r);}
