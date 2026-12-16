"""Outward-rounded fixed-point intervals. Every primitive is integer arithmetic."""
from dataclasses import dataclass
from fractions import Fraction as F
import json
from pathlib import Path
B=10**18
up=lambda n,d:-((-n)//d)
@dataclass(frozen=True)
class I:
 lo:int;hi:int
 def __add__(x,y):
  y=ii(y);return I(x.lo+y.lo,x.hi+y.hi)
 __radd__=__add__
 def __neg__(x):return I(-x.hi,-x.lo)
 def __sub__(x,y):return x+(-ii(y))
 def __rsub__(x,y):return ii(y)+(-x)
 def __mul__(x,y):
  y=ii(y); products=(x.lo*y.lo,x.lo*y.hi,x.hi*y.lo,x.hi*y.hi)
  return I(min(products)//B, up(max(products),B))
 __rmul__=__mul__
 def rec(x):
  assert x.lo*x.hi>0, (x.lo,x.hi)
  return I(B*B//x.hi,up(B*B,x.lo)) if x.lo>0 else -(-x).rec()
 def __truediv__(x,y):return x*ii(y).rec()
 def sq(x):
  q=max(x.lo*x.lo,x.hi*x.hi)
  p=min(x.lo*x.lo,x.hi*x.hi) if x.lo*x.hi>0 else 0
  return I(p//B,up(q,B))
 def out(x):return [x.lo/B,x.hi/B]
def ii(x):
 if isinstance(x,I):return x
 f=F(x)*B;return I(f.numerator//f.denominator,up(f.numerator,f.denominator))
def ir(a,b):return I(ii(a).lo,ii(b).hi)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def scale(x,s):return x[0]*s,x[1]*s
def realcross(x,y):return x[0]*y[0]+x[1]*y[1]
def imagcross(x,y):return x[0]*y[1]-x[1]*y[0]
def bary(a,b,r,t):
 z=ii(a),t; Z=(a*a+r.sq()-t.sq(),2*a*t)
 # Norm factored to prevent false zero via interval subtraction.
 norm=(a*a+(r-t).sq())*(a*a+(r+t).sq())
 inv=Z[0]/norm, -Z[1]/norm
 inv2=mul(inv,inv); dx=scale(mul(inv2,inv),-8*r)
 return (scale(mul(inv2,z),2*b),scale(inv2,2*b),scale(mul(dx,z),b),scale(dx,b))
def stress(r,t):
 A,Bb,Ax,Bx=tuple(add(x,y) for x,y in zip(bary(1,1,r,t),bary(5,40,r,t)))
 H=realcross(A,Bb)
 J=r*(realcross(A,Bx)-realcross(Bb,Ax))
 K=-imagcross(A,Ax)-r.sq()*imagcross(Bb,Bx)
 return 4*(3*H+J), 8*(2*H+J-K), 8*(2*H+J+K)
def cells(a,b,n):
 return [(a+i*(b-a)/n,a+(i+1)*(b-a)/n) for i in range(n)]
def rectangular():
 roi=[F(18,25),F(83,100),F(49,25),F(101,50)]
 q=tuple([+10**100,-10**100] for _ in range(3))
 for a,b in cells(*roi[:2],96):
  for c,d in cells(*roi[2:],96):
   st=stress(ir(a,b),ir(c,d))
   for v,w in zip(q,st):v[0]=min(v[0],w.lo);v[1]=max(v[1],w.hi)
 assert q[0][0]>0 and q[1][1]<0 and q[2][0]>0, q
 return dict(roi=[float(x) for x in roi], grid=[96,96],rho=I(*q[0]).out(),q_minus=I(*q[1]).out(),q_plus=I(*q[2]).out())
def rays():
 # t=ell*y and r=ell(1-y), ell in [2.70,2.90], y in [0,1].
 # lower rectangular Riemann envelope integrates all prefixes, not just endpoints.
 Lsteps=25; n=480;floors=[];late=[]; negloose=0
 for a,b in cells(F(27,10),F(29,10),Lsteps):
  L=ir(a,b); acc=ii(0); floor=10**100; loss=ii(0)
  for c,d in cells(F(0),F(1),n):
   t=L*ir(c,d);r=L*ir(1-d,1-c)
   src=L*r*stress(r,t)[1]; dh=ii(d-c)
   # piecewise constant lower source; if both prefix endpoints are positive,
   # their connecting lower estimate is positive throughout the interval.
   lower=I(src.lo,src.lo); acc=acc+lower*dh
   floor=min(floor,acc.lo)
   loss=loss+I(-min(src.lo,0),-min(src.lo,0))*dh
  assert floor>0,(a,b,floor/B,acc.lo/B)
  floors.append(floor/B);late.append(acc.lo/B);negloose=max(negloose,loss.hi/B)
 return dict(launch_bounds=[2.7,2.9],grid=[Lsteps,n],first_and_following_gridpoint_prefix_lower_min=min(floors),terminal_lower_min=min(late),negative_only_upper_max=negloose)
if __name__=='__main__':
 # Initial global DEC for b=5: derivative's possibly negative cross term uses the exact
 # max of x/((x+1)(x+b²))≤1/(1+b)²; excess coefficient 2(1+b)−4(b−1)²/(1+b)>0.
 b=F(5); cross=2*(1+b)-4*(b-1)**2/(b+1)
 assert cross==F(4,3)
 out=dict(initial_cross_margin=str(cross),rectangle=rectangular(),rays=rays())
 print(json.dumps(out,indent=2));Path('certificate.json').write_text(json.dumps(out,indent=2)+'\n')
