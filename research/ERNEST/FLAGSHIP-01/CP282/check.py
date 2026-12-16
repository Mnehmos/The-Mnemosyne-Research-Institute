import json,numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss
from fractions import Fraction
def f(r):return 1-2/r+.64/r**2+r*r/64
def fr(r):return 2/r**2-1.28/r**3+r/32
def frr(r):return -4/r**3+3.84/r**4+1/32
def replay(n):
 z,w=leggauss(n);h=(15*z**2-5*z**4+z**6)/16;hp=(30*z-20*z**3+6*z**5)/16;phi=15/8*(1-z*z)**2
 ri=brentq(f,.35,.45);s=-fr(ri); E=.8
 rows=[]
 for delta in (1e-3,1e-4,1e-5,1e-6):
  for eta in (.25,1.,1.4,delta**.5):
   ell=eta*delta; r=ri-delta+ell*h; Rxx=phi/ell; F=f(r); Fx=fr(r)*hp; Fxx=frr(r)*hp**2+fr(r)*Rxx
   A=Fxx/2;B=Fx*hp/(2*r);C=-(F*Rxx+Fx*hp/2)/r;D=(1-F*hp**2)/r**2
   Bfall= -(E**2)*Rxx/r-C
   rho=((1-F*hp**2)/r**2-(Fx*hp+2*F*Rxx)/r)/(8*np.pi)
   pr=(-(1-F*hp**2)/r**2+Fx*hp/r)/(8*np.pi)
   background=.64/(8*np.pi*r**4)-3/(64*8*np.pi)
   rhofall=-E**2*Rxx/(4*np.pi*r)-(pr+background)
   rhofall_check=(E**2/F)*(rho+pr)-(pr+background)
   boost_err=max(abs(rhofall-rhofall_check))/max(abs(rhofall))
   assert boost_err<1e-10
   # Density averaged by a fixed shape pulled back along the freely falling line.
   # delta small: proper time tau(x)= integrate dx/sqrt(E^2-f(x)).
   xx=np.linspace(-1,1,4097);rr=ri-delta+ell*(15*xx**2-5*xx**4+xx**6)/16
   vv=E/np.sqrt(E**2-f(rr))
   tau=np.r_[0,np.cumsum((vv[1:]+vv[:-1])/2*np.diff(xx))]
   tau-=tau[len(xx)//2]
   g=lambda x:np.maximum(0,1-x*x)**2
   actual=ell*np.dot(w,rhofall*g(np.interp(z,xx,tau))**2*E/np.sqrt(E**2-F))
   pred=-E**2/(4*np.pi*ri)*np.dot(w,phi*g(z)**2)
   rows.append(dict(delta=delta,eta=eta,static_lapse_error=float(max(abs(F/(s*delta)-(1-eta*h)))),
      static_scaled_center_R0101=float(ell*fr(ri-delta)*(15/8)/(2*s*delta)),
      static_center_limit=float(-eta*15/16),fall_angular_scaled_sup=float(ell**2*max(abs(Bfall))),
      falling_local_energy_limit_error=float(abs(actual/pred-1)),max_boost_relative_error=float(boost_err)))
 # weighted clamped H^2 quotient upper bounds only, not claimed optimal
 a=Polynomial([1,0,-2,0,1]); polyphi=(15/8)*a
 integral=lambda aa: (aa.integ()(1)-aa.integ()(-1))
 rational=Fraction(float(integral(a.deriv(2)**2)/integral(polyphi*a*a))).limit_denominator(10**6)
 modes=[];P0=Polynomial([0,1])
 for m in (1,2,4,6):
  trial=[a*P0**(2*i) for i in range(m)]
  gg=np.array([x(z) for x in trial]);dd=np.array([x.deriv(2)(z) for x in trial])
  A=(dd*w)@dd.T;B=(gg*(w*phi))@gg.T
  ev=eigh(A,B,eigvals_only=True)[0]
  modes.append(dict(m=m,upper_ratio=float(ev),length_coefficient=float((ev/(3*np.pi))**(1/3))))
 return dict(root=ri,kappa=s,rows=rows,ratio_first=str(rational),variational=modes)
if __name__=='__main__':
 a,b=replay(48),replay(88)
 assert b['ratio_first']==a['ratio_first']=='1001/50'
 assert max(abs(x['upper_ratio']-y['upper_ratio']) for x,y in zip(a['variational'],b['variational']))<1e-7
 assert b['variational'][-1]['upper_ratio']<b['variational'][0]['upper_ratio']
 assert b['rows'][-3]['falling_local_energy_limit_error']<.00003
 print(json.dumps(b,indent=2))
