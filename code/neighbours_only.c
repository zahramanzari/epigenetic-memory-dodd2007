// Neighbours-only version of the Dodd et al. model (stochastic simulation).
// Usage: ./neighbours_only N F runs mode tmax seed
//   mode 0: start all M, stop when A > 1.5 M (lifetime of the memory)
//   mode 1: start with one border in the middle, stop at all A or all M (border crossing, ~N^2)
// Output: N F mean_time standard_error censored_runs   (time = attempted conversions per nucleosome)
// States: 0 = A, 1 = U, 2 = M
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t s[2]={0x9E3779B97F4A7C15ULL,0xBF58476D1CE4E5B9ULL};
static inline uint64_t nx(void){uint64_t a=s[0],b=s[1],r=a+b;b^=a;s[0]=((a<<55)|(a>>9))^b^(b<<14);s[1]=(b<<36)|(b>>28);return r;}
static inline double u01(void){return (nx()>>11)*(1.0/9007199254740992.0);}
int main(int c,char**v){int N=atoi(v[1]);double F=atof(v[2]);int runs=atoi(v[3]);int mode=atoi(v[4]);double tmax=atof(v[5]);s[0]^=atoi(v[6])*0x1234567ULL;
 double al=F/(1+F);int st[512];double sum=0,sum2=0;int cens=0;
 for(int r=0;r<runs;r++){int M=0,A=0;
  for(int i=0;i<N;i++){st[i]=(mode==1&&i<N/2)?0:2;}
  for(int i=0;i<N;i++){if(st[i]==2)M++;else if(st[i]==0)A++;}
  long long k=0,kmax=(long long)(tmax*N);int done=0;
  while(k<kmax){k++;int n1=nx()%N;int x=st[n1],y=x;
   if(u01()<al){int n2; if(n1==0)n2=1;else if(n1==N-1)n2=N-2;else n2=(nx()&1)?n1+1:n1-1;
     int z=st[n2]; if(z!=1&&z!=x) y=x+(z>x?1:-1);}
   else{double q=u01(); if(x==1){if(q<1.0/3)y=2;else if(q<2.0/3)y=0;} else if(q<1.0/3)y=1;}
   if(y!=x){if(x==2)M--;else if(x==0)A--; if(y==2)M++;else if(y==0)A++; st[n1]=y;
     if(mode==0){ if(A>1.5*M){done=1;break;} }
     else { if(M==N||A==N){done=1;break;} } }
  }
  double t=(double)k/N; if(!done)cens++; sum+=t;sum2+=t*t;}
 double m=sum/runs; printf("%d %g %.4g %.3g %d\n",N,F,m,sqrt(sum2/runs-m*m)/sqrt(runs),cens);}
