"""Demonstrate the exact fixed-profile stress window on an analytic regular control."""
import numpy as np,csv
from scipy.integrate import solve_ivp
from constraints import Model
from numpy import pi
p=Model('analytic',140,.009)
x=.75
D,Q,J=p.C(x);d=-D;j=abs(J);lo=Q/(2*(d-j));hi=Q/d
with open('fixed_radius.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow('r G u D Q J0 u_lower u_upper rho max_null'.split())
 for G in [0.,.2,3.,10.,30.,100.]:
  def rhs(t,z):
   d,q,j=p.C(t);u=np.sqrt(max(z[0],0.))
   return [(1-z[0])/t-8*pi*G*t*(z[0]*d+u*q)]
  a=1-8*pi*G*(p.C(p.r[0])[0]+p.C(p.r[0])[1])*p.r[0]**2/3
  z=solve_ivp(rhs,(p.r[0],x),[a],rtol=2e-12,atol=1e-14,method='DOP853',max_step=.01)
  u=np.sqrt(z.y[0,-1]);rho=u*u*D+u*Q;K=2*u*u*(D+abs(J))+u*Q
  w.writerow([x,G,u,D,Q,J,lo,hi,rho,K])
