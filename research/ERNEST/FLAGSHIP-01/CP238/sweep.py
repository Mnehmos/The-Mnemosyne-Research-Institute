"""Explore endpoint-optimal coherent proposals; re-solve before scoring them."""
import numpy as np,json
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
from pathlib import Path
from cp236 import basis,G
from optimize import base_env,positive_fixed
from design import eig,control_seed,anchor
from dual import sym
def extremizer(c,g,k,L,aux,s,cut,EE,aimF):
 R,V=g.sol(s);F=V*V
 Z,coef,e=eig(c,g,k,L,aux,cut)
 A,B,ap,bp=[a[0] for a in basis([s],k,L,True)]
 U,W=np.split(Z,2,axis=0)
 a,b,da,db=A@U,B@W,ap@U,bp@W
 Q=4*sym(a,b);BB=2*(sym(b,da)-sym(a,db));rho=-2*BB/R**2+2*Q/R**3
 n=len(e);t=(1-aimF)/(8*np.pi*G*R**2)/EE
 def fn(u,x=False):
  w,v=eigh(Q-u*rho,subset_by_index=[n-1,n-1],check_finite=False)
  return (w[0]+u*t,v[:,0]) if x else w[0]+u*t
 opt=minimize_scalar(fn,bracket=(-1.,1.),method='brent',options={'xtol':5e-10})
 if not opt.success:return None,float('nan')
 w,v=fn(opt.x,True)
 q=Z@v
 theta=np.vdot(q,c)
 q=q*np.exp(1j*np.angle(theta)) # retain a fixed phase overlap, then scan the signed alternative.
 return q,float(w*8*np.pi*G*EE/(R*(1-aimF)))
def main():
 L=36.;z,g,k,aux,ref,s0=base_env(L,36);EE=19.5
 c,h,inf=positive_fixed(control_seed('mixplus',z,g,k,L,aux,ref)*np.sqrt(EE),g,k,L,aux,EE)
 s=anchor(c,h,k,L)['s'];out=[]
 for a in [s-.35,s,s+.35]:
  for cap in [18.,34.]:
   q,U=extremizer(c,h,k,L,aux,a,cap,EE,.01)
   if q is None:continue
   for t in [-.24,.15,.35,.65,1.]:
    root=t
    seed=(np.sqrt(max(0,1-t*t))*c+root*np.sqrt(EE)*q)
    cs,gi,inf=positive_fixed(seed,h,k,L,aux,EE,maxit=12)
    r=dict(loc=float(a),cut=cap,amplitude=t,frozen_bound=U,projection=inf)
    if cs is not None:
     d=anchor(cs,gi,k,L);r['self']=d
     if d['accept'] and d['Lambda']>.75 and .0015<d['F']<.03:
      np.savez(f'sweep-{len(out)}.npz',coef=cs,k=k,L=L)
    out.append(r);print('SWEEP',a,cap,t,U,None if cs is None else r['self'],flush=True)
    Path('sweep.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':main()
