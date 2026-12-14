"""Exact on-shell spin sum and numerical integration over a conservative total-momentum superset."""
import numpy as np,json
from fractions import Fraction as F
from math import exp
from numpy.polynomial.legendre import leggauss
M=.75;r=.15;K=np.sqrt(7)/4;k=.06
R=3*r+k;emin=3*np.hypot(M,K-r)-np.hypot(M,k);emax=3*np.hypot(M,K+r)-M
def quad(n):
 a,w=leggauss(n)
 rad=(a+1)*R/2
 px=rad[:,None]*np.sqrt(1-a*a)[None,:]
 pz=K+rad[:,None]*a[None,:]
 mag=px**2+pz**2
 A=np.maximum(np.sqrt(4+mag),emin)
 B=np.maximum(A,emax)
 o=A[...,None]+(B-A)[...,None]*(1+a)*.5
 s=o*o-mag[...,None]
 b=np.sqrt(np.maximum(0,1-4/s))
 W=(2*np.pi/(2*np.pi)**4)*(R/2)*w[:,None,None]*w[None,:,None]*w*(rad**2)[:,None,None]*(B-A)[...,None]/2
 out={}
 for sign in [-1,1]:
  xi=o-sign*pz[...,None]
  K1=xi**4*b**3*(1/3-b*b/5)/(16*np.pi)
  vals={}
  for mode,omega in [('timelike',o),('null',xi)]:
   vals[mode]={str(sigma):float(np.sqrt(np.sum(W*K1*np.exp(-(sigma*omega)**2)))) for sigma in [0,1.,2.,3.,4.]}
  out[str(sign)]=vals
 return out
c=F(565,1000)*F(4,3)*F(51,100)**3*F(3737,1000)**4*F(1,4)/(16*48*F(314,100)**4)
assert (1-4/F(2565,1000)**2)**3<F(1,16) and c<F(81,10000)**2
assert F(2005,1000)**2<4+F(151,1000)**2
bounds=dict(KL=f"{float(c)**.5:.12g}",central_gate3= .0081*exp(-4.5*2.005**2),ingoing_gate3=.0081*exp(-4.5*2.156**2))
r={str(n):quad(n) for n in [24,44,80]};r['analytic_envelope']=bounds
json.dump(r,open('norm_result.json','w'),indent=2)
print(json.dumps(r['80'],indent=2))
