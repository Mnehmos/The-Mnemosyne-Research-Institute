"""Independent quadrature of dimensionless upper envelopes, not exact kernels."""
import json,numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
def ell(k,r):return k**(-.5)*(1+r)**(-1/6)
def env(k,r,d):
 m=(1+r)**(1/3)
 return ell(k,r)*(1+ell(k,r)*d)*(d/m)**(-2.75)
def calc(k,D,A):
 B=k**(-.5)*(1+D)**(1/6)
 fw=[]
 for r in np.linspace(0,D,47):
  m=(1+r)**(1/3); L=A*m;U=4*k;l=ell(k,r)
  # Log-domain integration is independent of the proof's dyadic summation.
  x=quad(lambda t:env(k,r,np.exp(t))*np.exp(t),np.log(L),np.log(U),epsabs=1e-14)[0] if L<U else 0.
  x+=2*(k*l)**(-3.5) # units constants from exact tail integration absorbed
  fw.append(float(x/B))
 rv=[]; cases=[]
 grid=np.unique(np.r_[np.linspace(-1.08*D,3*D,121),0.0,-D,np.geomspace(max(k/2,3*D),1e9*k,45)])
 for e in grid:
  # On the accepted strip rho+e>=A(1+rho)^(1/3) its derivative condition is positive at crossing
  f=lambda r:e+r-A*(1+r)**(1/3)
  R=0. if f(0)>=0 else (brentq(f,0,D) if f(D)>0 else D)
  H=min(D,4*k-e)
  m=0.
  if H>R:
   x0=e+R;x1=e+H
   m=quad(lambda t:env(k,np.exp(t)-e,np.exp(t))*np.exp(t),np.log(x0),np.log(x1),epsabs=1e-14)[0]
  # Independent high-part row envelope integrated over all halo energies.
  t=0.
  if e>=k:
   E=e+k/np.sqrt(27)
   t=quad(lambda r:ell(k,r)**(-3.5)*(E**(-4.5)+k**(-3.)*E**(-1.5)),0,D,epsabs=1e-14)[0]
  x=(m+t)/B
  rv.append(float(x));cases.append(float(e))
 return dict(k=k,D=float(D),A=A,forward_max=max(fw),reverse_max=max(rv),reverse_max_e=cases[np.argmax(rv)],rows_checked=len(rv),uv_last=rv[-1])
out=[calc(k,z*np.sqrt(k),A) for k in (64,512,4096,2**20,2**32) for z in (.3,1) for A in (4.,9.)]
assert max(max(v['forward_max'],v['reverse_max'])for v in out)<1
print(json.dumps(out,indent=2))
