"""Direct arithmetic checks for CP184. The lower bound is analytical."""
from math import pi,sqrt,cos,exp,hypot
import json,cmath,random
import numpy as np
from scipy.special import spherical_jn
from scipy.integrate import quad
from numpy.polynomial.hermite import hermgauss
rng=random.Random(184)
def amplitudes(p,m,r,k):
 e=hypot(p,m); L=k if k>0 else -k-1; z=p*r
 g=sqrt((e+m)/(pi*e))*z*spherical_jn(L,z)/(r*sqrt(2*pi/abs(k)))
 j=L-1 if k>0 else L+1
 h=(1 if k>0 else -1)*sqrt((e-m)/(pi*e))*z*spherical_jn(j,z)/(r*sqrt(2*pi/abs(k)))
 return g,h,e
H,W=hermgauss(48)
assert abs(sum(W)/sqrt(pi)-1)<1e-13
errs=[]
for j in range(200):
 p,q,r,m,ss=[rng.uniform(a,b) for a,b in [(1,14),(1,14),(.25,4),(.0,2.),(.45,2.5)]]
 # Limit r/s_1 so formula check isn't dominated by cancellation/rounding.
 if r/ss>3.:continue
 k=rng.choice((-4,-2,-1,1,2,4))
 g,h,e=amplitudes(p,m,r,k);G,J,E=amplitudes(q,m,r,k)
 t=(e+E)/2
 for sign in [-1,1]:
  c=(g+sign*1j*h)/sqrt(2);d=(G+sign*1j*J)/sqrt(2)
  S=np.array([[0,1],[-1,0]])
  M=np.array([[-m,-k/r],[-k/r,m]])
  a=np.array([g,h]);b=np.array([G,J])
  v=np.array([1,-sign*1j])/sqrt(2);u=v.conj()
  # c=v†a; actual sign in L is opposite sign of c, since iS v=sign*v.
  z=v.conj()@M@u
  lhs=a@(2*t*(np.eye(2)+sign*1j*S)+M)@b
  rhs=4*t*c.conjugate()*d+z*c.conjugate()*d.conjugate()+z.conjugate()*c*d
  errs.append(abs(lhs-rhs))
  z0=(-1)*(-1)**(k if k>0 else -k-1)
  a0=z0*cmath.exp(sign*2j*r*E)
  b0=z0*cmath.exp(sign*2j*r*e)
  A=z*a0+z.conjugate()*b0.conjugate()
  # e^{±i phase diff} from the first Gaussian and cos of the midpoint from the second.
  U=t+H/(sqrt(2)*ss);Q=2*np.sum(W*np.real(z*z0*np.exp(sign*2j*r*U)))/sqrt(pi)
  q1=cmath.exp(-sign*1j*r*(e-E))*exp(r*r/(2*ss*ss))*Q
  errs.append(abs(A-q1))
assert max(errs)<5e-9,max(errs)
O={}
for m in (0,1,3):
 for r in (.65,2.):
  for k in (-4,-2,-1,1,2,4):
   L=k if k>0 else -k-1
   errs2=[]
   for cen in (32,128,512,2048,8192):
    a=[]
    for p in np.linspace(cen,cen+16,321):
     g,h,e=amplitudes(p,m,r,k);c=(g+1j*h)/sqrt(2)
     rat=c.conjugate()/c
     a.append(abs(rat-(-1)*(-1)**L*cmath.exp(2j*r*e)))
    errs2.append((cen,max(a),cen*max(a)))
   assert errs2[-1][1] < errs2[0][1]/100
   O[f'{m},{r},{k}']=errs2
# Exact Gaussian tail shift moment via quadrature, for nontrivial positive and negative shifts.
mom_errors=[]
for d in (-2.,-.45,.3,1.6):
 for n in (1,2,3):
  sig=1.2
  expect=exp(n*(n+1)*d*d/(2*sig*sig))
  val=quad(lambda y: exp(-.5*y*y+n*(d*(sig*y+d)-d*d/2)/(sig*sig))/sqrt(2*pi),-18,18,epsabs=1e-10)[0]
  mom_errors.append(abs(val-expect)/expect)
assert max(mom_errors)<1e-10
print(json.dumps(dict(kernel_and_midpoint_max_error=max(errs),shift_Markov_moment_max_relative_error=max(mom_errors),phase_residuals=O),indent=2))
