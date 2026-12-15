"""Finite-box fixed-point and causal ray follow-through for the screened state."""
from pathlib import Path
import json,numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import simpson
from scipy.optimize import brentq
from run import setup,spec,block,bg,bq,derv,turning_for,comp,quadrature,basis,G
from prior233 import rhs,step
def fixed(L,kgr,scale,rtol=3e-8,nmax=22):
 s,w,k,A,B,v=setup(L,kgr)
 dim=np.linspace(1e-4,L,int(np.ceil(L/.013))+1)
 c,ini=spec(block(s,w,k,A,B,bg(s)),v); c*=scale
 progress=[]
 for j in range(nmax):
  Q=bq(*derv(k,L,c,dim))
  sol,info=turning_for(L,dim,*Q,1.)
  if info['turn']:
   return None,None,None,None,dict(L=L,k=float(k[-1]),scale=scale,turn=True,step=j,info=info,progress=progress)
  r=sol.sol(s)[0]
  C=block(s,w,k,A,B,r); cp,q=spec(C,v); cp*=scale
  err=float(np.linalg.norm(cp-c)/np.linalg.norm(cp))
  _,u=spec(C,c)
  progress.append([err,u['negative_fraction'],info['min_F']])
  if err<rtol:
   # Avoid using an unconstrained updated field with the previous metric.
   return c,sol,k,(s,w,A,B),dict(L=L,k=float(k[-1]),scale=scale,turn=False,converged=True,step=j+1,info=info,progress=progress,
        total_energy=u['signed_energy']*16*np.pi,proper_norm=float(np.vdot(c,c).real),residual_negative=u['negative_fraction'])
  # The studied cases use unrelaxed iteration; preserve any failure to converge.
  c=cp
 return c,sol,k,(s,w,A,B),dict(L=L,k=float(k[-1]),scale=scale,turn=False,converged=False,step=nmax,info=info,progress=progress)
def evolved(c,geo,k,L,center,dx,end=.52,width=1.52):
 extent=dx*round(width/dx)
 gx=np.arange(-round(extent/dx),round(extent/dx)+1)*dx
 x=gx+center;assert x[0]>.35 and 2*end+.10<gx[-1]
 R,U=geo.sol(x); a,b,da,db=derv(k,L,c,x)
 Z=np.zeros((8,len(x)),complex);Z[0]=R
 Z[4]=a;Z[5]=b;Z[6]=a.conj();Z[7]=b.conj()
 initial_P=comp(R,*bq(a,b,da,db))
 n=max(100,int(np.ceil(end/(dx/4))));dt=end/n;T=np.arange(n+1)*dt
 trace=[];resid=[]
 for j,t in enumerate(T):
  o,q=rhs(Z,dx,0.,True)
  R,S,P,S0,Rx,Sx,Px,Rxx,rho,pr,pt,flux,_,_=q
  E=np.exp(2*S)
  tau_m=rho+pr-2*flux; tau_p=rho+pr+2*flux
  Gt=o[2].real+Rxx-2*(S0*P+Sx*Rx)+4*np.pi*G*R*E*(rho+pr)
  Gx=Px-Sx*P-S0*Rx+4*np.pi*G*R*E*flux
  m=max(np.max(abs((Gt+2*Gx)[abs(gx)<=t+.06])),np.max(abs((Gt-2*Gx)[abs(gx)<=t+.06])))
  Lm=CubicSpline(gx,np.stack([R,(P+Rx)/E,(P-Rx)/E,tau_p,tau_m,rho]),axis=1)
  trace.append([t,*Lm(-t).tolist(),*Lm(t).tolist()])
  resid.append(float(m))
  if j<n:Z=step(Z,dt,dx,0.)
  assert np.all(np.isfinite(Z)) and Z[0].real.min()>.28
 data=np.array(trace);A=data[:,1:7];B=data[:,7:13]
 ein=simpson(-4*np.pi*G*A[:,0]*A[:,4],x=T)-A[-1,2]+A[0,2]
 eout=simpson(-4*np.pi*G*B[:,0]*B[:,3],x=T)-B[-1,1]+B[0,1]
 q=np.flatnonzero((B[:-1,1]>0)&(B[1:,1]<=0))
 C=CubicSpline(T,B,axis=0)
 cross=brentq(lambda x:C(x)[1],T[q[0]],T[q[0]+1]) if len(q) else None
 early_in=float(C(cross)[2]) if cross is not None else None
 return dict(dx=dx,end=end,dt=dt,center=center,initial_R=float(A[0,0]),start=[float(A[0,1]),float(A[0,2])],end_in_ray=A[-1].tolist(),end_out_ray=B[-1].tolist(),
     inward_light_max=float(np.max(A[:,2])),outward_light_min=float(np.min(B[:,1])),min_inward_stress=float(np.min(A[:,4])),min_outgoing_stress=float(np.min(B[:,3])),
     simultaneous_expansion_count_on_inward=int(np.sum((A[:,1]>0)&(A[:,2]>0))),simultaneous_trapping_count_on_outward=int(np.sum((B[:,1]<0)&(B[:,2]<0))),
     first_outgoing_zero=cross,inward_at_outgoing_zero=early_in,radial_affine_errors=[float(ein),float(eout)],tube_constraints=max(resid),initial_min_rho=float(np.min(initial_P[:,0])),
     extent=float(extent),curve=data[::max(1,n//80)].tolist())
def main():
 runs=[]; saved=[]
 for L,h,gain in [(24,22,.45),(36,24,.45),(36,36,.45),(48,24,.45),(36,24,.465),(36,24,.475),(36,36,.475),(36,24,.485)]:
  c,geo,k,aux,info=fixed(L,h,gain);runs.append(info)
  print('PICARD',L,h,gain,{k:v for k,v in info.items() if k!='progress'},info['progress'][-1:] if info['progress'] else [],flush=True)
  if L==36 and h==36 and gain in (.45,.475) and info.get('converged'):saved.append((c,geo,k,L,info,aux))
 for c,geo,k,L,info,aux in saved:
  s=np.linspace(1e-4,L,8001)
  p=geo.sol(s)[1]; center=float(s[np.argmin(p**2)])
  # A denser UV calculation on the same self-consistent finite-box metric.
  s1,w,k1,A,B,_=setup(L,44.); A0,B0=basis(s1,k,L)
  a,b=np.split(c,2); cv=np.r_[A.T@(w*(A0@a)),B.T@(w*(B0@b))]
  _,audit=spec(block(s1,w,k1,A,B,geo.sol(s1)[0]),cv)
  info['enriched_negative_fraction']=audit['negative_fraction']
  info['most_compact_s']=center
  info['evolution']=[]
  for dx,width in [(.02,1.52),(.01,1.52),(.005,1.52),(.005,1.60)]:
   z=evolved(c,geo,k,L,center,dx,width=width)
   info['evolution'].append(z)
   print('RAY',{k:v for k,v in z.items() if k not in ['curve']},flush=True)
 Path('selfsolve.json').write_text(json.dumps(runs,indent=1)+'\n')
if __name__=='__main__':main()
