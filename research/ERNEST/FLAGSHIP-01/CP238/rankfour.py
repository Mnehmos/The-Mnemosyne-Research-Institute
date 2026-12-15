"""Rank-four frozen support problem, reproducible at larger cutoff."""
import json,numpy as np
from pathlib import Path
from scipy.linalg import svd
from scipy.optimize import minimize_scalar
from cp236 import basis,setup,block,G
from optimize import base_env,M
from design import anchor
from dual import sym
def main():
 L=36.; c,g,k0,aux,ref,s0=base_env(L,36);s0=anchor(c,g,k0,L)['s'];E=ref['total_energy']
 radii=[s0-.4,s0,s0+.4]
 xmax=128.
 # Fine quadrature for high frequencies (8-point Gaussian nodes per .045 interval).
 from cp236 import quadrature
 s,w=quadrature(L,.045);k=np.arange(1,int(np.floor(L*xmax/np.pi))+1)*np.pi/L
 P,T=basis(s,k,L)
 C=block(s,w,k,P,T,g.sol(s)[0])
 U,e,V0=svd(C,full_matrices=False,check_finite=False)
 U,e,V=U[:,::-1],e[::-1],V0.T[:,::-1]
 keep=e>=.34;U,e,V=U[:,keep],e[keep],V[:,keep]
 rows=[]
 for x in radii:
  R,S=g.sol(x);target=(1-S*S)/(8*np.pi*G*R*R*E)
  A,B,Ap,Bp=[v[0] for v in basis([x],k,L,True)]
  sw=np.sqrt(2*M*e)
  full=np.stack((A@U/sw,B@V/sw,Ap@U/sw,Bp@V/sw))
  for cut in [6,18,36,48,64,80,96,112,124]:
   z=full[:,e<=cut];n=z.shape[1]
   J,R4=np.linalg.qr(z.T,mode='reduced')
   ua,vb,da,db=R4.T
   Q=4*sym(ua,vb);Bq=2*(sym(vb,da)-sym(ua,db));D=-2*Bq/R**2+2*Q/R**3
   ad=lambda mu:np.linalg.eigh(Q-mu*D)
   def fn(mu):
    v=ad(mu)[0][-1]
    return max(0,v)+mu*target
   solve=minimize_scalar(fn,bracket=(-1,1),method='brent',options={'xtol':2e-11})
   es,W=ad(solve.x); v=W[:,-1]
   assert es[-1]>0
   val=fn(solve.x)*8*np.pi*G*E/(R*(1-S*S))
   rd=float(v@D@v)
   dense_diff=None
   if cut in [6,18,36]:
    a,b,da0,db0=z
    Qd=4*sym(a,b);Dq=-4*(sym(b,da0)-sym(a,db0))/R**2+2*Qd/R**3
    from scipy.linalg import eigh
    ls=eigh(Qd-solve.x*Dq,subset_by_index=[n-1,n-1],check_finite=False)[0][0]
    dense_diff=float(abs(ls-es[-1]));assert dense_diff<1e-10
   rows.append(dict(s=float(x),F=float(S*S),R=float(R),cut=cut,N=n,lambda_upper=float(val),
     density_error=float(rd-target),dense_support_difference=dense_diff,actual_min=bool(x==s0),
     Weyl_gap=float(es[-1]-es[-2])))
   print(x,cut,val,rd-target,flush=True)
 Path('rankfour.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':main()
