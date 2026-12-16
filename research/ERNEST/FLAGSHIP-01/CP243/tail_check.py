import json
from pathlib import Path
import numpy as np
from scipy.linalg import svd,svdvals
from scipy.optimize import minimize_scalar
from method import *
from cp236 import quadrature
def main():
 z,k0,L,aux,meta=make()
 _,p,g,C,info=min((q for q in z if q[3]),key=lambda q:q[3][0]['F']);ctr=C[0]['s']
 rows=[]
 for cutoff in (36,48,72,96):
  s,w=quadrature(L,.07 if cutoff>=72 else .11)
  k=np.arange(1,int(np.floor(L*cutoff/np.pi))+1)*np.pi/L
  Am,Bm=basis(s,k,L);R=g.sol(s)[0]
  Qc=block(s,w,k,Am,Bm,R)
  U,e,Vh=svd(Qc,full_matrices=False,check_finite=False)
  de=(4*np.pi/E0)
  for width in (.12,.24,.48):
   ll=ctr-width/2;rr=ctr+width/2
   # Split at the parent curvature zero, avoiding the absolute-value kink.
   x1,w1=quad(ctr-width/4,width/2,96)
   x2,w2=quad(ctr+width/4,width/2,96)
   x=np.r_[x1,x2];q=np.r_[w1,w2]/2
   r,up,d,rho,r2,m=geom(p,g,k0,L,x);gpen=float(q@(1+2*np.maximum(-r2,0)/d))
   v=np.linspace(ll,rr,2401); res=minimize_scalar(lambda u:float(geom(p,g,k0,L,[u])[-1][0]),bounds=(ll,rr),method='bounded')
   ground=float(min(geom(p,g,k0,L,[ll,rr])[-1].min(),res.fun))
   A,B=basis(x,k,L)
   for cap in [18,24,36,48,60,72]:
    if cap>cutoff:continue
    il=e<=cap
    ps=(A@U[:,il]+B@Vh.T[:,il])*np.sqrt(E0/(2*M*e[il]))*np.sqrt(4*np.pi*q/m)[:,None]
    assert ps.shape[1]>0
    # Independent SVD of the linear positive-channel response operator.
    lp=float(svdvals(ps,check_finite=False)[0]**2)
    tail=E0/(2*cap*width*ground)
    b=lp+tail-gpen
    row=dict(cutoff=cutoff,frequencies=len(e),width=width,cutoff_low=cap,low_modes=int(il.sum()),low=lp,tail=tail,mean_penalty=gpen,cap_subtract_penalty=b,mass_min_numerical=ground)
    print(cutoff,width,cap,b,flush=True);rows.append(row)
  Path('tail.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
