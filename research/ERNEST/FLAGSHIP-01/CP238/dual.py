"""Energy-whitened exact two-observable numerical range on frozen slices."""
import numpy as np,json
from pathlib import Path
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
from cp236 import basis,G
from optimize import base_env,positive_fixed
from design import eig,control_seed,anchor
sym=lambda a,b:(np.outer(a,b)+np.outer(b,a))/2

def endpoint(c,g,k,L,aux,s,cut,cap):
 R,V=g.sol(s);F=V*V
 Z,coef,e=eig(c,g,k,L,aux,cut)
 A,B,ap,bp=[a[0] for a in basis([s],k,L,True)]
 U,W=np.split(Z,2,axis=0)
 a,b,da,db=A@U,B@W,ap@U,bp@W
 Q=4*sym(a,b)
 Bm=2*(sym(b,da)-sym(a,db))
 rho=-2*Bm/R**2+2*Q/R**3
 n=len(e)
 target=(1-F)/(8*np.pi*G*R**2)/cap
 rl,rh=eigh(rho,subset_by_index=[0,0])[0][0],eigh(rho,subset_by_index=[n-1,n-1])[0][0]
 if not rl<target<rh:return dict(cut=cut,n=n,feasible=False,density_target=float(target),density_span=[float(rl),float(rh)])
 def opt(mu,vec=False):
  E,X=eigh(Q-mu*rho,subset_by_index=[n-1,n-1],check_finite=False)
  return (float(E[0]+mu*target),X[:,0]) if vec else float(E[0]+mu*target)
 ans=minimize_scalar(opt,bracket=(-1.,0.,1.) if opt(0.)<min(opt(-1.),opt(1.)) else (-1.,1.),
   method='brent',options={'xtol':1e-11})
 val,v=opt(ans.x,True)
 mass=float(v@rho@v);q=float(v@Q@v)
 norm_analytic=2*(float(a@b)+float(np.linalg.norm(a)*np.linalg.norm(b)))
 top=eigh(Q,subset_by_index=[n-1,n-1])[0][0]
 assert abs(norm_analytic-top)<2e-15
 return dict(cut=cut,n=n,feasible=True,F=float(F),R=float(R),s=float(s),rho_target_per_E=float(target),rho_derived_per_E=mass,
   dual_mu=float(ans.x),Q_upper_per_E=val,Lambda_upper_at_E=float(val*8*np.pi*G*cap/(R*(1-F))),
   numerical_gap=float(val-q),unconstrained_Q_upper_per_E=float(top),radius_constraint_only=True)
def main():
 L=36.;z,g,k,aux,ref,s0=base_env(L,36)
 rows=[]
 for label,es in [('parent',17.951881809856708),('mixplus',19.5),('short',19.5)]:
  if label=='parent':c,h=z,g
  else:c,h,geo=positive_fixed(control_seed(label,z,g,k,L,aux,ref)*np.sqrt(es),g,k,L,aux,es)
  s=anchor(c,h,k,L)['s']
  result=[endpoint(c,h,k,L,aux,s,cut,es) for cut in [1.5,3.,6.,12.,18.]]
  rows.append(dict(seed=label,E=es,initial=anchor(c,h,k,L),result=result))
  print(label,[(r['cut'],r.get('Lambda_upper_at_E')) for r in result],flush=True)
 Path('dual.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':main()
