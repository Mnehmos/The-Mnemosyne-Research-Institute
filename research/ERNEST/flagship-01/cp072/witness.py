"""Primal of finite outward-shell relaxation, not a matched Cauchy slice."""
import json
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
from scipy.integrate import cumulative_simpson
from carrier import make_base, optimize, rows, kernels

def witness(R,hs,capmode="none",center=False):
  n=int(2.4*R)+72 if np.isfinite(R) else 160
  nx=16
  B=make_base(R,4.,2.,0.,hs,n,nx)
  maxz=(-np.inf,None,None)
  bounds=B['RHS'].copy()
  bounds[0]=1/R if np.isfinite(R) else 0.
  p,w=B['grid'];E,a,b=kernels(p,w)
  for k,bl in enumerate(B['blocks']):
    Z,D,Sh=[bl[x] for x in ('Z','D','Sh')]
    K=np.concatenate((np.eye(len(Z))[None,:,:],D[None,:,:],Sh),axis=0)
    cap=np.r_[1.,bounds]
    def c(x):return cap-np.einsum('i,kij,j->k',x,K,x)
    def cj(x):return -2*np.einsum('kij,j->ki',K,x)
    s=optimize(B)['y'];H=Z-s[0]*D-np.tensordot(s[1:],Sh,axes=(0,0))
    e,V=eigh(H)
    rng=np.random.default_rng(72020)
    for q in [V[:,-1],V[:,-2],V[:,-1]*.6,*rng.normal(0,.17,(7,len(Z)))]:
        aopt=minimize(lambda x:-x@Z@x,q,jac=lambda x:-2*Z@x,
                    constraints=[dict(type='ineq',fun=c,jac=cj)],method='SLSQP',options={'maxiter':1350,'ftol':2e-13})
        v=aopt.x
        if min(c(v))>=-1e-10 and -aopt.fun>maxz[0]: maxz=(-aopt.fun,v,k)
  zz,v,k=maxz
  bl=B['blocks'][k];wt=bl['Q']@v;EE=E if np.isfinite(R) else np.tile(E,2)
  x=np.linspace(0,80,4001)
  if np.isfinite(R):x=np.unique(np.r_[x,np.array(hs)/4])
  de=[]
  for l in range(0,len(x),24):
      V=rows(x[l:l+24],p,a,b,R,k)
      de.extend(8*np.pi*np.sum((V@wt)*(V@(EE*wt)),axis=1))
  de=np.array(de);F=cumulative_simpson(de,x=x,initial=0)
  qmargin=F-np.array(x)/(2*R) if np.isfinite(R) else F
  g=np.argmax(qmargin)
  mass_diag={}
  if center and np.isfinite(R):
      for dr in (.25,.125):
          xx=np.linspace(-R,80,2*int(np.ceil((R+80)/(2*dr)))+1)
          xx=np.unique(np.r_[xx,0.])
          out=[]
          for l in range(0,len(xx),48):
              V=rows(xx[l:l+48],p,a,b,R,k)
              out.extend(8*np.pi*np.sum((V@wt)*(V@(EE*wt)),axis=1))
          I=cumulative_simpson(out,x=xx,initial=0);rr=xx+R
          q=np.divide(2*R*I,rr,out=np.zeros_like(rr),where=rr>0)
          mass_diag[str(dr)]=dict(qR=float(q[np.searchsorted(xx,0.)]),q_max=float(max(q)),q_min=float(min(q)),
                                r_at_qmax=float(rr[np.argmax(q)]),enclosed_F_at_R_plus_80=float(I[-1]))
  rhs_phase=np.r_[1/R, np.array(hs)/(8*R)] if np.isfinite(R) else np.zeros(len(hs)+1)
  return dict(finite=bool(np.isfinite(R)),R=R if np.isfinite(R) else None,hs=hs,n=n,nx=nx,par=k,norm=float(v@v),z_div_R=zz,z=zz*R if np.isfinite(R) else None,
              local_density_div_R=float(v@bl['D']@v),
              shell_signed_fractions=[float(v@a@v) for a in bl['Sh']],
              d_local_if_finite=float(R*(v@bl['D']@v)) if np.isfinite(R) else None,
              scan_largest_exterior_excess_fraction=float(qmargin[g]),scan_location=float(x[g]),
              worst_scanned_limit_fractions=[float(F[j]) for j in (100,400,800,1600,2400,4000)],mass_diag=mass_diag,y=v.tolist())
if __name__=='__main__':
 for R,hs in [(np.inf,(1,2,4,8)),(np.inf,(1,2,4,8,12,16,24,32)),(1800.,(1,2,4,8)),(5200.,(1,2,4,8,12,16,24,32))]:
    print(json.dumps(witness(R,hs)),flush=True)
