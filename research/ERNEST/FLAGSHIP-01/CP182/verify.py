#!/usr/bin/env python3
"""CP182 exact rational certificates and two independent simple controls."""
from fractions import Fraction as F
from math import sqrt, pi, exp, sin, cos, factorial, log
import cmath, json, random
P={
 'weak':(F('.14'),F('.000116253'),F('.000116285'),F('.88')),
 'strong':(F('.32'),F('.000163678'),F('.000163728'),F('.78'))
}
R=F(18)
def sqrt_up(x,n=100000):
 from math import isqrt
 return F(isqrt((x*n*n).numerator//(x*n*n).denominator)+1,n)
def exp_neg_upper(a):
 return 1/sum((a**i/F(factorial(i)) for i in range(60)),F(0))
def ceil_dec(v,n=10):
 scale=10**n
 a=-((-v.numerator*scale)//v.denominator)
 return f'{a//scale}.{a%scale:0{n}d}'
def bench():
 records=[]
 for name,(p,rho_min,rho_max,eg) in P.items():
  assert eg**2*(1+2*p)<1 and F(13,10)**2>1+2*p
  for r in map(F,[2,4,8,12]):
   bmass=(8*F(22,7)/3)*rho_max*(1+p)
   fall=2*F(22,7)*rho_max*((1+p)/3+p)*r*r/(1-bmass*r*r)
   e0=max(eg,1-fall)
   for k in [1,2,4]:
    A=F(200,49)/(r*r)
    B=F(13,10)*(1+k/(r-F(13,20)))
    c=sqrt_up(1+(k/r)**2)/2
    d=e0-c
    if d<=0:continue
    for s in map(F,[2,3,4,5,6]):
     beta=4*s*s*d
     # Includes both +/-k magnetic multiplets; two directions are not separately bounded.
     ceiling=2*A*(F(k,3))*s*exp_neg_upper(2*s*s*d*d)*((e0+B)/beta**2+1/beta**3)
     records.append(dict(star=name,r=int(r),abs_k=k,sigma=int(s),gap_floor=round(float(d),9),
                         max_percent_of_min_fluid=ceil_dec(100*ceiling*F('.01')/rho_min)))
 return records
def form_check():
 # Compare radial bilinears with independent midpoint representation, including flux.
 rng=random.Random(182);err=[0.,0.]
 for i in range(300):
  R=rng.uniform(1,12);k=rng.choice([-4,-2,-1,1,2,4]);q=k/R
  e=[rng.uniform(.5,5) for j in range(7)]
  u=[rng.uniform(-1,1) for j in e];v=[rng.uniform(-1,1) for j in e]
  a=[complex(rng.uniform(-1,1),rng.uniform(-1,1)) for j in e]
  D=lambda x:sum(a[j]*x[j] for j in range(7))
  du=[(w+1)*y-q*x for w,x,y in zip(e,u,v)]
  dv=[(1-w)*x+q*y for w,x,y in zip(e,u,v)]
  rho=(D(u).conjugate()*D([w*x for w,x in zip(e,u)])+D(v).conjugate()*D([w*x for w,x in zip(e,v)])).real
  p=(D(v).conjugate()*D(du)-D(u).conjugate()*D(dv)).real
  J=.5*(D(u).conjugate()*D([w*x for w,x in zip(e,v)])-D(v).conjugate()*D([w*x for w,x in zip(e,u)])+D(u).conjugate()*D(du)+D(v).conjugate()*D(dv)).imag
  A=0j;C=0j
  for j,w in enumerate(e):
   for l,z in enumerate(e):
    t=(w+z)/2; X=u[j]*v[l]-v[j]*u[l];f=a[j].conjugate()*a[l]
    A+=f*((2*t-1)*u[j]*u[l]+(2*t+1)*v[j]*v[l]-q*(u[j]*v[l]+v[j]*u[l]))
    C+=f*(-2j*t*X)
  err[0]=max(err[0],abs(A-(rho+p)))
  err[1]=max(err[1],abs(C-2*J))
 assert max(err)<2e-13,err
 return err
def flat_check():
 # Flat k=-1, r=2, normalized in momentum p.
 # Exact basis g=sqrt((e+1)/(pi e))*sin(pr), h=-sqrt((e-1)/(pi e))*(sin(pr)/(pr)-cos(pr)).
 # On t=e+[-1,1], the isolated negative directional branch trace has logarithmic growth.
 r=2.;mu2=1+1/r**2;sigma=1.;norm=sqrt(2/pi)
 def area(p):
  e=sqrt(1+p*p);x=p*r
  g=sqrt((e+1)/(pi*e))*sin(x); h=-sqrt((e-1)/(pi*e))*(sin(x)/x-cos(x))
  n=g*g+h*h;q=-1/r
  M=-g*g+h*h-2*q*g*h
  value=0.
  for i in range(16):
   z=-1+(i+.5)/8;t=e+z;S=sqrt(4*t*t+mu2)
   proj=(n-M/S)/2
   value+=(mu2/(S+2*t))*proj*norm*exp(-2*z*z)/8
  return value/(2*pi*r*r)
 vals={}
 for n in [4,16,64]:
  for step in [8,16,32]:
   vals[f'{n}_{step}']=sum(area(n+(i+.5)/step) for i in range(n*step))/step
 target=mu2/(16*pi*pi*r*r)*log(2)
 # integral factor of g^2 over [-1,1]
 from math import erf
 target*=erf(sqrt(2))
 assert abs(vals['64_32']/target-1)<2e-3
 assert abs(vals['64_16']/vals['64_32']-1)<5e-4
 return dict(octave_trace=vals,asymptotic_octave=target)
# exp(.5)<1.65 from finite Taylor and a geometric positive remainder.
a=sum((F(1,2)**j/F(factorial(j)) for j in range(8)),F(0))+F(1,2)**8/F(factorial(8))*F(18,17)
assert a<F(33,20)
out=dict(benchmark=bench(),form_check_max_error=form_check(),flat_directional_feature=flat_check())
print(json.dumps(out,indent=2))
