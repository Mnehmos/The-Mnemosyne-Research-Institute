"""Arbitrary strictly positive-frequency floor sign tests and separate L2 gain bounds."""
from fractions import Fraction as F
from math import factorial
import json,mpmath as m
from random import Random
rng=Random(268)
for j in range(1000):
 r=F(rng.randint(1,500),rng.randint(1,100));a=4*r*r
 n=int(a)
 # Using Omega=r, sigma=1: n=floor(4 Omega²), hence n+1 > 4 Omega².
 assert n==int(4*r*r) and n+1>4*r*r
 # Divide the Taylor-jet determinant by the positive (1/n!)².
 assert a/F(n+1)-1<0
m.mp.dps=900
def fd(om,n,hh):
 x=[hh*j for j in range(n+2)]
 F=[[(2*om+u+v)*m.exp(u*v) for v in x]for u in x]
 def w(k):
  return [(-1)**(k-i)*m.binomial(k,i)/(m.factorial(k)*hh**k) if i<=k else m.mpf(0) for i in range(n+2)]
 a,b=w(n),w(n+1)
 def dot(x,y):return m.fsum(z*t for z,t in zip(x,y))
 def M(x):return [dot(q,x) for q in F]
 U,V=dot(a,M(a)),dot(a,M(b));W=dot(b,M(b))
 assert U>0 and W>0 and V*V>U*W,(om,n,hh,U,W,V*V/(U*W))
 q=[(aa-bb*V/W)*m.exp(xx**2/2) for aa,bb,xx in zip(a,b,x)]
 norm=dot(q,q);E=(U-V*V/W)/2/norm
 # Re-evaluate with the original unfactored Gaussian kernel.
 K=[[(om+(u+v)/2)*m.exp(-(u-v)**2/2) for v in x]for u in x]
 Z=dot(q,[dot(j,q)for j in K])/norm
 assert abs((Z-E)/E)<m.mpf('1e-190')
 # All the actual 2x2 submatrices are positive when omega >= 1/2.
 ratios=[]
 for i,u in enumerate(x):
  for j,v in enumerate(x):
   if j<=i:continue
   a0,a1=om+u,om+v
   ratios.append(K[i][j]**2/(a0*a1))
 assert max(ratios)<1
 return dict(floor=float(om),n=n,n_modes=n+2,h=m.nstr(hh,6),max_omega=m.nstr(om+x[-1],14),
             bad_pair=False,det=m.nstr(U*W-V*V,15),jet_min_ratio=m.nstr(1-V*V/(U*W),15),
             normalized_discrete_current=m.nstr(E,15),coefficients=[m.nstr(z/m.sqrt(norm),80) for z in q])
cases=[fd(m.mpf(x),int(4*x*x),m.mpf('0.000002')/q) for x in (1,2,3) for q in (1,2)]
for c in cases:print(c['floor'],c['n_modes'],c['max_omega'],c['jet_min_ratio'],c['normalized_discrete_current'],flush=True)
m.mp.dps=75
z=[]
for om in map(m.mpf,[0,.5,1,2,3,6]):
 # sqrt(weight) Fourier convolution; beta=0 is separately finite.
 H=m.exp(-2*om**2)/(2*m.pi)*m.quad(lambda t:t*t*m.exp(-4*om*t-2*t*t),[0,1,3,10])
 cap=m.exp(-2*om**2)/(64*m.pi*om**3) if om else 1/(16*m.sqrt(2*m.pi))
 assert H<=cap*(1+m.mpf('1e-70'))
 z.append(dict(floor=float(om),HS_sq=float(H),simple_cap=float(cap)))
json.dump(dict(cases=cases,amplitude_bound=z),open('gaussian.json','w'),sort_keys=True,indent=2)
print('1000 exact negative derivativeJet determinants; all finite tests and L2 gain bounds passed.')
