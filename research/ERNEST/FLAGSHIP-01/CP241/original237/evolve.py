"""Coupled null-ray replay on newly constrained data, not frozen transport."""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
from cp236 import derv,G
from prior233 import rhs,step

def follow(c,geo,k,L,ctr,dx,end=.52,width=1.6,offsets=(-.24,-.16,-.08,0,.08,.16,.24)):
 n=round(width/dx); x=np.arange(-n,n+1)*dx
 launch=np.asarray(offsets)
 use=.05+max(abs(launch))
 assert 2*end+use+.10<x[-1] and ctr+x[0]>.24
 s=ctr+x; R,V=geo.sol(s); a,b,da,db=derv(k,L,c,s)
 Z=np.zeros((8,len(s)),complex);Z[0]=R;Z[4:6]=[a,b];Z[6:8]=[a.conj(),b.conj()]
 nt=int(np.ceil(end/(dx/4))); T=np.linspace(0,end,nt+1);dt=T[1]
 buf=[];con=[];masscon=[]
 for j,t in enumerate(T):
  hz,v=rhs(Z,dx,0.,True)
  R,S,P,S0,Rx,Sx,Px,Rxx,rho,pr,pt,f,_,_=v
  E=np.exp(2*S)
  ta_m=rho+pr-2*f;ta_p=rho+pr+2*f
  Gt=hz[2].real+Rxx-2*(S0*P+Sx*Rx)+4*np.pi*G*R*E*(rho+pr)
  Gx=Px-Sx*P-S0*Rx+4*np.pi*G*R*E*f
  good=abs(x)<=t+use
  con.append(float(max(abs((Gt+2*Gx)[good]).max(),abs((Gt-2*Gx)[good]).max())))
  Q=R/2/G*(1+(P**2-Rx**2)/E)
  mres=np.gradient(Q,x,edge_order=2)-4*np.pi*R**2*(rho*Rx-f*P)
  masscon.append(float(abs(mres[good]).max()))
  vals=CubicSpline(x,np.column_stack([R,(P+Rx)/E,(P-Rx)/E,ta_p,ta_m,rho]))
  buf.append(np.array([vals(launch-t),vals(launch+t)]))
  if j+1<len(T):Z=step(Z,dt,dx,0.)
  assert np.all(np.isfinite(Z)) and np.min(Z[0].real)>.25,(j,t,np.min(Z[0].real))
 buf=np.array(buf)
 dose=[]
 for side,q in enumerate((buf[:,0],buf[:,1])):
  ds=2 if side==0 else 1; ts=4 if side==0 else 3
  D=cumulative_simpson(-4*np.pi*G*q[:,:,0]*q[:,:,ts],x=T,initial=0,axis=0)
  e=float(abs(D-(q[:,:,ds]-q[0,:,ds])).max())
  rays=[]
  for i,s0 in enumerate(launch):
   init=q[0,i]; f=q[:,i]
   opt=int(np.argmax(f[:,ds]))
   valid=(f[:,1]>0)&(f[:,2]>0)
   trapped=(f[:,1]<0)&(f[:,2]<0)
   rr=q[:,i,ds]
   cross=np.where(rr[:-1]*rr[1:]<0)[0]
   zs=CubicSpline(T,f,axis=0)
   roots=[]
   for a0 in cross:
    tt=brentq(lambda z:zs(z)[ds],T[a0],T[a0+1])
    roots.append([float(tt),*zs(tt).tolist()])
   rays.append(dict(offset=float(s0),init=init.tolist(),end=f[-1].tolist(),peak=f[opt].tolist(),peak_t=float(T[opt]),
        minimum=float(np.min(f[:,ds])),span_both_positive=float(dt*sum(valid)),span_both_negative=float(dt*sum(trapped)),
        first_both_positive=float(T[np.argmax(valid)]) if valid.any() else None,first_both_negative=float(T[np.argmax(trapped)]) if trapped.any() else None,
        max_signed_dose=float(D[:,i].max()), min_stress=float(f[:,ts].min()),roots=roots,
        curve=np.column_stack((T,f,D[:,i]))[::max(1,nt//65)].tolist()))
  dose.append(dict(slope_error=e,rays=rays))
 return dict(dx=dx,dt=dt,end=end,ctr=ctr,halfwidth=float(x[-1]),max_constraint=max(con),max_mass_gradient_residual=max(masscon),inward=dose[0],outward=dose[1])
