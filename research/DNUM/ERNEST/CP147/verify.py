from fractions import Fraction as F
from decimal import Decimal as D, getcontext
import json
getcontext().prec=85
zero=D(0); one=D(1); two=D(2); three=D(3); q2=one/2; mstar=two/3
A=lambda x:(one-x*x/6).sqrt()
f=lambda x:(one-x)**3*(x+3)/(6*x*x)
fp=lambda x:-((x-one)**2*(x*x+two*x+three))/(three*x**3)
# Differentiation of 1 - 2 M*/x + 1/(2x²) - x²/6
fpp=lambda x:-8/(3*x**3)+3/x**4-one/3
ap=lambda x:-x/(6*A(x))
app=lambda x:-one/(6*A(x))-x*x/(36*A(x)**3)
def calc(d,k):
 x0=one-d; a=A(x0); b=f(x0).sqrt(); bp=fp(x0)/(2*b)
 bpp=fpp(x0)/(2*b)-fp(x0)**2/(4*b**3)
 u0=(a-b)/x0
 p0=(bp-ap(x0)-u0)/2
 n=2*(1+k)
 def state(x):
  u=u0+(u0+p0)*((x0/x)**n-1)/(1+k)
  p=p0+k*(u-u0)
  S=x*u; Sp=-u-2*p
  return u,p,A(x)-S,ap(x)-Sp
 def ms(x):
  _,_,B,_=state(x)
  return x*(f(x)-B*B)/2
 def mprime(x):
  _,_,B,Bp=state(x)
  return ((f(x)-B*B)+x*(fp(x)-2*B*Bp))/2
 Spp=2*(1+2*k)*(u0+p0)/x0
 Bpp=app(x0)-Spp
 w_pressure=(bpp-Bpp)/(one/b-one/a)
 mpp=x0*b*(bpp-Bpp)
 inertia=x0*(a-b)/a
 w_mass=mpp/inertia
 assert abs(w_pressure-w_mass)<D('1e-73') and abs(mprime(x0))<D('1e-75')
 assert u0>abs(p0) and w_mass>0
 xl=one-D('.55')*d; xr=one-D('.45')*d
 assert mprime(xl)>0>mprime(xr)
 for _ in range(220):
  x=(xl+xr)/2
  if mprime(x)>0: xl=x
  else: xr=x
 x=(xl+xr)/2; u,p,B,_=state(x); barrier=ms(x)
 assert B>0 and f(x)-2*barrier/x>0 and u>abs(p) and barrier>0
 # Derive small outward threshold by inverting the unsquared energy at x0.
 U=a+barrier/(x0*(a-b))
 v2=(U-a)*(U+a)
 assert abs((U-(a-b))**2-(f(x0)-2*barrier/x0+v2))<D('1e-72')
 for j in range(41):
  y=D('.48')+D('.024')*j
  u,p,B,_=state(one-y*d)
  assert u>abs(p) and B>0
 y=D('.7')
 poly=(y-1)**2*(4*y-1)/12
 err=abs(ms(one-y*d)/d**3-poly)
 assert err < 2*d.sqrt()
 return dict(delta=float(d),cs2=float(k), p_over_sigma=float(p0/u0),
  proper_omega2_over_delta=float(w_mass/d), static_time_omega2_over_delta4=float(f(x0)*w_mass/d**4),
  outer_saddle_y=float((one-x)/d), mass_gap_over_delta3=float(barrier/d**3),
  kick_v2_over_delta3=float(v2/d**3), profile_error=float(err))
assert F(1,2)**3/3-F(1,3)*(3*F(1,2)-1)**2/4==F(1,48)
rows=[calc(D(10)**(-j),k) for k in map(D,['0','.5','1']) for j in [2,3,4,6,8,10,12]]
for r in rows:
 if r['delta']==1e-12:
  for k,w in [('proper_omega2_over_delta',.5),('static_time_omega2_over_delta4',1/3),('outer_saddle_y',.5),('mass_gap_over_delta3',1/48),('kick_v2_over_delta3',1/24)]:
   assert abs(r[k]-w)<1e-5,(k,r[k],w)
with open('result.json','w') as out: json.dump(rows,out,indent=2);out.write('\n')
print('21 high-precision cases; pressure/mass equivalence, signed junction, DEC and cubic-limit checks passed')
print(rows[-1])
