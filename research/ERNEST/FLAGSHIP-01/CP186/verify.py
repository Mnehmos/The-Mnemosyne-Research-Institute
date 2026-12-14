"""Numerical falsification controls for independent analytic CP186 estimates."""
import cmath, math, json
import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn as jn,spherical_yn as yn
from pathlib import Path
def obs(z,k,m=0.,r=1.):
 n=k if k>0 else -k-1
 j=jn(n,z);jp=jn(n,z,True);f=z*j;g=j+z*jp
 rho=z/r/(math.hypot(z/r,m)+m)
 c=f+1j*rho*(g+k*f/z)
 return c.conjugate()/c
def carrier(z,k):
 l=k if k>0 else -k-1
 return (-1)**(l+1)*cmath.exp(2j*z)
def approx(z,k,m=0.,r=1.):
 l=k if k>0 else -k-1
 L=l*(l+1);s=math.sqrt(L)
 q=math.sqrt(1-L/z**2)
 phase=z*q+s*math.asin(s/z)-l*math.pi/2
 rho=z/r/(math.hypot(z/r,m)+m)
 c=math.sin(phase)+1j*rho*(q*math.cos(phase)+k/z*math.sin(phase))
 return c.conjugate()/c
def wkb_certificate_control(z,l):
 L=l*(l+1);s=math.sqrt(L);q=math.sqrt(1-L/z**2)
 A=q**(-.5);Ap=-L/(2*z**3*q**2.5)
 h=jn(l,z)+1j*yn(l,z);hp=jn(l,z,True)+1j*yn(l,z,True)
 # i z h^1 behaves as exp(i(z-l pi/2)).
 actual=1j*z*h; deriv=1j*(h+z*hp)
 W=cmath.exp(1j*(z*q+s*math.asin(s/z)-l*math.pi/2))
 T=s/(z*q)
 I=(5*T**3/12+(T-math.atan(T))/4)/s if s else 0.
 v=L/(2*q**3*z**3)+L*L/(4*q**5*z**5)
 # Change x=z/y; independently integrate the residual over the full half-line.
 def density(y):
  qb=math.sqrt(1-L*y*y/z**2)
  return 1.5*L*y*y/(z**3*qb**3)+1.25*L*L*y**4/(z**5*qb**5)
 R=quad(density,0,1,epsabs=1e-13,epsrel=2e-11)[0]
 assert abs(I-R)<max(1e-12,1e-9*R) and I<=v+1e-12
 perturb=math.expm1(I)
 return dict(z=z,l=l,q=q,residual_I=I,residual_integral_error=abs(I-R),error=abs(actual-A*W),enclosure=A*perturb,
             derivative_error=abs(deriv-(Ap+1j*q*A)*W),derivative_enclosure=abs(Ap+1j*q*A)*perturb)
def run():
 grids=[]
 for z in (256,1024,4096,16384,65536,262144):
  for b in (.3,.5,.65):
   for s in (-1,1):
    k=s*int(round(z**b));real=obs(z,k);p=carrier(z,k);a=approx(z,k)
    grids.append(dict(z=z,k=k,beta=b,carrier_error=abs(real-p),corrected_error=abs(real-a),
       square_root_limit_error=abs(real/p-cmath.exp(1j)) if b==.5 else None))
 for u in grids:
  if u['beta']==.5 and u['z']>=65536:
   assert u['square_root_limit_error']<.012,(u)
 signed=[]
 for z in (256,1024,4096,16384):
  for t in (.2,.5,.8,.9,.96):
   n=math.floor(t*z);g=wkb_certificate_control(z,n)
   assert g['error']<=g['enclosure']+2e-9
   assert g['derivative_error']<=g['derivative_enclosure']+2e-9
   for k in (n,-n):
    for m in (0.,1.):
     error=float(abs(obs(z,k,m)-approx(z,k,m)))
     signed.append(dict(z=z,k=k,m=m,angular_fraction=t,ratio_error=error))
   g['fraction']=t
   checks.append(g)
 # At a fixed angular fraction and a zero of our WKB phase, the shear is
 # absent; at a quarter-period it can dominate. Reports do not claim it
 # acts as a universal constant phase shift.
 near=[]
 for z in (256,1024,4096,16384):
  for scale in (.5,1.,2.,4.):
   # Stay below turning by order z^(1/3), not a fixed fraction.
   ell=round(z-scale*z**(1/3))
   a=wkb_certificate_control(z,ell)
   near.append(dict(z=z,scale=scale,l=ell,q=a['q'],outgoing_relative_error=a['error']*math.sqrt(a['q']),amplitude_relative_upper=a['enclosure']*math.sqrt(a['q'])))
 return dict(growing_order=grids,scalar_residual_checks=checks,signed_ratios=signed,near_turning_diagnostics=near)
checks=[]
if __name__=='__main__':
 d=run()
 Path('result.json').write_text(json.dumps(d,indent=2)+'\n')
 print('families and signed ratio controls',len(d['growing_order']),len(d['signed_ratios']))
