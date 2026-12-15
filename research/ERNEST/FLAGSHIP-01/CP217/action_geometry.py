"""Independent quadrature at the dangerous-mask boundary, both turns."""
import json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import lambertw
om=1/np.sqrt(27.); x0=3-2*np.log(2.)
def w(x):
 z=lambertw(np.exp(x/2-1)).real
 return np.sqrt(z/(1+z))/(2*(1+z))
def one(k,rho,A,chi):
 E=k*om-rho
 # Exact threshold at minimum traveling detuning: (rho-q)^2 >= chi E A (1+q)^(1/3).
 f=lambda q:(rho-q)**2-chi*E*A*(1+q)**(1/3)
 if f(0)<0:return []
 Q=brentq(f,0.,rho,xtol=1e-10)
 results=[]
 for frac in (0.,.5,1.):
  q=frac*Q; dd=A*(1+q)**(1/3); v=k*om-q
  D=(rho-q)**2/(E*dd)
  root=(rho-q)**2/(2*E)
  # Numerically stable squared gap identity.
  assert abs(2*E*root-(rho-q)**2)<=1e-14*(rho-q)**2
  assert abs(q-Q)>1e-12 or abs(D-chi)<1e-7
  for side,bound in [(-1,-4.),(1,8.)]:
   loc=lambda z:x0 if z==0 else brentq(lambda t:k*(om-w(t))-z,*sorted([x0,bound]),xtol=1e-13)
   x,t=loc(q),loc(rho)
   a=quad(lambda xx:np.sqrt(max(0.,(k*(om-w(xx))*(-1)+rho)*(k*w(xx)+E))),*sorted([t,x]),epsabs=1e-7)[0]
   assert a>0
   results.append(dict(k=k,rho=rho,q=q,side=side,ratio=D,action=a,scaled=a/np.sqrt(k),crossing_selected=bool(root>=dd)))
 return results
ctrl=[]
for k in (2**14,2**17,2**21,2**25,2**29,2**33,2**37,2**41):
 for r in np.unique(np.r_[np.geomspace(np.sqrt(k)*.25,.032*k,40), .016*k]):
  ctrl+=one(k,r,4.,.5)
assert ctrl and min(r['scaled'] for r in ctrl)>.01
print(json.dumps(dict(cases=len(ctrl),minimum_scaled=min(r['scaled'] for r in ctrl),minimum_near_turn=min(r['scaled'] for r in ctrl if r['q']>=r['rho']/2),minimum_inner=min(r['scaled'] for r in ctrl if r['q']<r['rho']/2),exact_crossing_cases=sum(r['crossing_selected'] for r in ctrl),points=ctrl),indent=2))
