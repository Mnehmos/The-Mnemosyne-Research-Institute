from math import pi
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar,brentq
import json
from certify import C,D
c=np.array(C,float);d=np.array(D,float)
def stress(r,t):
 z=d+1j*t; g=r*r+z*z
 a=c@(2*r*z/g**2); b=c@(2*r*r/g**2)
 ar=c@(2*z/g**2-8*r*r*z/g**3)
 br=c@(4*r/g**2-8*r**3/g**3)
 W=(a.conjugate()*br-b.conjugate()*ar).real
 Y=(a.conjugate()*b).real/r
 K=-(a.conjugate()*ar+b.conjugate()*br).imag
 rho=4*(W+2*Y)/r**2
 return rho,4*W/r**2,4*Y/r**2,4*K/r**2,8*(W+Y-K)/r**2,8*(W+Y+K)/r**2
def reduced(r,t,S):
 z=d+1j*(t+S*r); den=d+1j*(t-S*r)
 B=c/(den*z**2);return 64*(B.sum().conjugate()*(B/z).sum()).real
def integ(l,y,eps=2e-10):
 return quad(lambda t:(l-t)*stress(l-t,t)[4],0,l*y,epsabs=eps,epsrel=eps,limit=500)[0]
def mass(R):
 return quad(lambda r:4*pi*r*r*stress(r,0)[0],0,R,limit=500,epsabs=2e-9,epsrel=2e-10)[0]
rng=np.random.default_rng(255)
check=[abs(stress(r,t)[4 if k<0 else 5]-reduced(r,t,k)) for r,t in zip(np.geomspace(.002,35,168),rng.uniform(0,22,168)) for k in [-1,1]]
l=21.64; y=22/45
val=integ(l,y); e=mass(np.inf)
early=[(s,integ(l,s)) for s in np.linspace(0,1,201)]
roots=[]
for (s1,v1),(s2,v2) in zip(early,early[1:]):
 if v1*v2<0:roots.append(brentq(lambda y:integ(l,y),s1,s2,xtol=1e-13))
mx=minimize_scalar(lambda r:-2*mass(r)/r,bounds=(.2,5),method='bounded')
summ=dict(energy_analytic=16*pi*pi*sum(6*a*b/(w+v)**4 for a,w in zip(C,D) for b,v in zip(C,D)),energy_integrated=e,
 independent_tensor_max_difference=max(check),ell=l,y=y,prefix=val,prefix_over_E=val/e,
 before_negative_band=integ(l,.2),terminal_prefix=integ(l,1.),
 root_diagnostics=roots,launch_q=stress(l,0)[4],
 minimum_prefix_sample=min(early,key=lambda p:p[1]),full_prefix_grid=early,
 current_at_left=stress(l*(1-y),l*y),
 inferred_weak_gain_per_GE=-4*pi*val/e,
 launch_flat_proxy_max_2M_over_r=(-mx.fun),launch_flat_proxy_rmax=mx.x)
assert abs(summ['energy_analytic']-e)<1e-8 and max(check)<2e-9 and val<0
json.dump(summ,open('independent.json','w'),indent=2,sort_keys=True)
print({k:v for k,v in summ.items() if k!='full_prefix_grid'})
