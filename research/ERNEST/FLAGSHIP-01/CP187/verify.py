"""Independent numerical controls for CP187, not a proof by gridding."""
from pathlib import Path
import math,json
import numpy as np
from scipy.special import spherical_jn,ai_zeros
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
pi=math.pi
ar,_,_,apr=ai_zeros(1); ai1=float(ar[0]); ap1=float(apr[0])
assert ai1<0 and ap1>0
const=pi*2**(1/3)*ap1**2
def root(l):
 nu=l+.5;f=lambda z:spherical_jn(l,z)
 return brentq(f,nu,nu+3.2*nu**(1/3),xtol=1e-11)
def fpacket(y,B,sg):
 # Unit dp norm after normalizing the quadrature in the variable y=pr-z0+1/2.
 return np.exp(-.5*B*B*y*y-1j*sg*B*B*y)
def limit_analytic(a,B):
 v=a*a*B*B/(B*B+2*a*a)
 mu=-2*v
 overlap=np.exp(-B**4/(B*B+2*a*a))/np.sqrt(pi*(B*B+2*a*a))
 return float(2*pi*overlap*(2*(v+mu*mu)/B**4-.5))
def fit(n,a,l,m,sg,nsig=7):
 nu=l+.5;zz=root(l);w,B0=leggauss(n); B=math.sqrt(3*a*a+1)
 y=w*nsig/B; dy=B0*nsig/B
 phi=fpacket(y,B,sg);phi/=math.sqrt(float(np.sum(abs(phi)**2*dy)))
 c=phi*dy
 y0=y-.5; q=zz+y0
 p=q;r=1.; E=np.hypot(p,m)
 src=q*spherical_jn(l,q);srcd=spherical_jn(l,q)+q*spherical_jn(l,q,True)
 scale=zz*spherical_jn(l,zz,True);G=src/scale;H=(p/(E+m))*(srcd+l*src/q)/scale
 amp=np.sqrt((E+m)/E)
 G*=amp;H*=amp
 Es=(E[:,None]+E[None,:])
 DD=G[:,None]*G[None,:]+H[:,None]*H[None,:]
 J=G[:,None]*H[None,:]-H[:,None]*G[None,:]
 X=G[:,None]*H[None,:]+H[:,None]*G[None,:]
 pq=(Es*(DD+sg*1j*J)-l*X + m*(H[:,None]*H[None,:]-G[:,None]*G[None,:]))/zz
 K=pq*np.exp(-.5*a*a*(E[:,None]-E[None,:])**2)
 exact=float(np.real(c.conj()@K@c)); lim=2*y[:,None]*y[None,:]+1.5+2j*sg*(y[:,None]-y[None,:])
 lim*=np.exp(-.5*a*a*(y[:,None]-y[None,:])**2)
 approx=float(np.real(c.conj()@lim@c))
 predicted=limit_analytic(a,B)
 assert abs(approx-predicted)<4e-10,(a,approx,predicted)
 return dict(order=l,sigma_over_r=a,mass=m,direction=sg,cutoff_sigmas=nsig,z0=zz,root_scaled=(zz-nu)/nu**(1/3),
       norming=scale**2*nu**(1/3),norming_reference=const,scaled_quadratic=exact,
       limiting_quadrature=approx,limiting_analytic=predicted,relative_error=abs(exact/predicted-1),
       one_electron_stress_r1=exact*zz*scale**2/(4*pi*pi))
def main():
 o=[];checks=[]
 for a in (.3,.7,1.,1.5):
  for l in (128,512,2048,8192,32768):
   for m,s in ((0.,1),(1.,-1)):
    q=fit(96,a,l,m,s);o.append(q)
    if l in (128,32768):
     u=fit(144,a,l,m,s,8)
     assert abs(u['scaled_quadratic']-q['scaled_quadratic'])<2e-9
     checks.append(abs(u['scaled_quadratic']-q['scaled_quadratic']))
    if a<=1. and l>=8192: assert q['scaled_quadratic']<0,q
 for l in (128,512,2048,8192,32768):
  # At very long gates the asymptotic expectation is exponentially small.
  # Keep the failed finite-order comparator rather than assume it is negative.
  q=fit(128,2.,l,0.,1);o.append(q)
 pairs=[]
 for a in (.3,2/3,1.,2.):
  for b in (.001,.03,.3,1.,3.):
   dd=1.5+2*b*b
   ratio=(1+4*b*b/dd**2)*math.exp(-4*a*a*b*b)
   if a>=2/3:assert ratio<1+1e-15
   pairs.append([a,b,ratio])
 out=dict(airy_root_reference=-ai1/2**(1/3),finite_modes=o,quadrature_refinement_worst=max(checks),pair_tests=pairs)
 Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
 for a in (.3,.7,1.,1.5,2.):
  v=[x for x in o if x['sigma_over_r']==a and x['direction']==1]
  print(a,'limit',v[0]['limiting_analytic'],'exact',[(x['order'],x['scaled_quadratic'],x['one_electron_stress_r1']) for x in v])
if __name__=='__main__':main()
