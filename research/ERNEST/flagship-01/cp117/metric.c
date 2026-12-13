#include <math.h>
int pg(int N,const double *rf,const double *r,const double *wt,const double *wcen,
       const double *en,const double *s,double *m,double *z,double *zf,double *af,double *ac) {
  double ln=0.; m[0]=0; zf[0]=0.;af[0]=1.;
  for(int i=0;i<N;i++) {
     double aa=wcen[i]*s[i]/r[i], bb=2*(m[i]+wcen[i]*en[i])/r[i];
     if(!(bb>0.)) return i+1;
     double d=sqrt(aa*aa+bb);
     z[i]=aa>=0?bb/(d+aa):d-aa;
     m[i+1]=m[i]+wt[i]*(en[i]-z[i]*s[i]);
     if(!(m[i+1]>0)) return i+1;
     zf[i+1]=sqrt(2*m[i+1]/rf[i+1]);
     double jump=(rf[i+1]-rf[i])*r[i]*s[i]/z[i];
     ac[i]=exp(ln+jump*.5);ln+=jump;af[i+1]=exp(ln);
  }
  return 0;
}
