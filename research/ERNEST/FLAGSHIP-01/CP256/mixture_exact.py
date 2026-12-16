"""Exact signed prefix and exact complete launch DEC for the C++ slab mixture."""
import json, numpy as np
import sympy as s
from witness import W,pol,scale
from prior.certify import bern_check
from exact import F,P,R,plus,times,exact_integral
from diagnostics import local
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
CF=[['-1.23402','5.80765','-9.43586','14.21917','-34.85704','87.4978','-141.09751','141.87410'],['3.99385','-23.29885','34.52814','-36.00663','60.17026','-132.25442','213.92092','-237.99640']]
C=[list(map(F,a)) for a in CF]
x=s.Symbol('x')
L=F(5);Y=F(19,50)
Fs=[pol((x+s.Rational(d*d))**2) for d in W]
D0=s.prod(Fs)
HJ=pol(0); Q=pol(0)
for c in C:
 H=sum((scale(v*d,D0.exquo(f)) for v,d,f in zip(c,W,Fs)),pol(0))
 J=sum((scale(v,D0.exquo(f)) for v,f in zip(c,Fs)),pol(0))
 HJ+=H*J;Q+=H*J+pol(x)*(H*J.diff()-J*H.diff())
la={name:{k:v for k,v in bern_check(p).items() if k!='min_bern'} for name,p in [('total_HJ',HJ),('total_Q',Q)]}
J=exact_integral(L,Y,W);I=(0,0)
for i in range(len(W)):
 for j in range(len(W)):
  I=plus(I,times(R(sum(a[i]*a[j] for a in C)),J[i][j]))
assert I[1]<0
EE=sum(c[i]*c[j]*6/(W[i]+W[j])**4 for c in C for i in range(len(W)) for j in range(len(W)))
rr=np.array(W,float);cc=np.array(C,float);energy=16*np.pi**2*float(EE)
def rhoq(r,t):
 r1=local(r,t,cc[0],rr);r2=local(r,t,cc[1],rr);return np.array(r1)+np.array(r2)
def M(R,t=0.):
 return quad(lambda r:4*np.pi*r*r*rhoq(r,t)[0],0,R,epsabs=1e-9,epsrel=2e-11,limit=250)[0]
def q_integral(l,y):
 return quad(lambda z:l*l*(1-z)*rhoq(l*(1-z),l*z)[4],0,y,epsabs=1e-11,epsrel=1e-10,limit=250)[0]
ind=q_integral(5.,.38)
assert abs(ind-float(F(sum(I),2*P)))<2e-11
En=[M(np.inf,t) for t in [0.,.65,1.3,1.9,2.4,5.]]
assert max(abs(e-energy) for e in En)<1e-7
ms=np.r_[np.geomspace(.04,20.,180)]
def con(r):return 2*M(r)/(r*energy)
a=np.array([con(r) for r in ms]); j=int(np.argmax(a)); mx=minimize_scalar(lambda r:-con(r),bounds=(ms[j-1],ms[j+1]),method='bounded')
qf=q_integral(5.,1.)
lin=float(-4*np.pi*ind/energy)
data=dict(widths=[str(d) for d in W],coefficients=CF,initial_DEC=la,ell='5',yend='19/50',prefix_integer_interval=I,prefix_interval_scale=P,prefix=float(F(sum(I),2*P)),energy_total=energy,numeric_E_discrepancy=max(abs(e-energy) for e in En),numeric_prefix=ind,numeric_full_center_prefix=qf,numeric_peak_flat_initial_concentration_per_energy=float(-mx.fun),numeric_peak_radius=float(mx.x),nominal_first_order_gain_per_GE=lin,nominal_first_order_gain_at_compactness_0p1=float(lin*.1/(-mx.fun)))
json.dump(data,open('mixture_exact.json','w'),indent=2,sort_keys=True);print(json.dumps(data,indent=2))
