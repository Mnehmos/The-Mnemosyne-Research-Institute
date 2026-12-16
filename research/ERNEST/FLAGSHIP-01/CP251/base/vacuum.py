"""Exact regular Minkowski and exterior Schwarzschild conformal vacuum edge traces."""
import numpy as np
from scipy.integrate import solve_ivp
def make_edge(tmax,xedge,rm,initial_r,velocity):
 # Z(R) is a tortoise coordinate, R only in vacuum portions. Hint: Z_t=P/F.
 lim=tmax+.04;mid=float(np.mean(xedge));anchor=initial_r
 def FT(r):
  if rm==0:return 1.+0*r,0*r
  return 1-rm/r,rm/r**2
 def z(r):return r if not rm else r+rm*np.log(r/rm-1)
 def ode(x,y):
  r,I=y;F,_=FT(r);p,_=velocity(r);Q=np.sqrt(F+p*p)
  return [Q,p/F]
 opts=dict(rtol=2e-13,atol=2e-14,dense_output=True,max_step=.02)
 back=solve_ivp(ode,[mid,mid-lim],[anchor,0.],**opts)
 fwd=solve_ivp(ode,[mid,mid+lim],[anchor,0.],**opts)
 def y(q):
  rr=fwd.sol(np.maximum(q,mid)); ll=back.sol(np.minimum(q,mid))
  return np.where(q>=mid,rr,ll)
 def fplus(x,sg):
  r,i=y(x);F,FR=FT(r);p,pR=velocity(r);Q=np.sqrt(F+p*p)
  A=(Q+sg*p)/F
  dR=(FR+2*p*pR)/(2*Q)+sg*pR
  dX=Q*(dR/(Q+sg*p)-FR/F)
  return z(r)+sg*i,A,dX
 def edge(t):
  X,A,DA=fplus(xedge+t,1); Y,B,DB=fplus(xedge-t,-1)
  Z=(X+Y)/2
  r=Z.copy() if rm==0 else np.maximum(rm*1.2,y(xedge)[0])
  if rm:
   for _ in range(6):r-=FT(r)[0]*(z(r)-Z)
   assert max(abs(z(r)-Z))<1e-11
  F,FR=FT(r);p=F*(A-B)/2
  S=np.log(F*A*B)/2; V=(FR*p/F+DA-DB)/2
  out=np.zeros((8,len(r)),complex);out[0]=r;out[1]=S;out[2]=p;out[3]=V
  return out
 return edge
def step_edges(q,t,dt,dx,g,l,r,rhs):
 def bc(a,t):
  a[:,:2]=l(t);a[:,-2:]=r(t)
  return a
 a=rhs(bc(q,t),dx,g);b=rhs(bc(q+dt*a/2,t+dt/2),dx,g)
 c=rhs(bc(q+dt*b/2,t+dt/2),dx,g);d=rhs(bc(q+dt*c,t+dt),dx,g)
 return bc(q+dt/6*(a+2*b+2*c+d),t+dt)
