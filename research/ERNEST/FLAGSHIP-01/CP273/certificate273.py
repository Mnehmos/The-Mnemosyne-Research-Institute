"""Exact-rational interval signs and a high/low sideband-gap certificate."""
from fractions import Fraction as F
from dataclasses import dataclass
from math import isqrt
import json
from pathlib import Path
@dataclass
class I:
 lo:F
 hi:F
 def __add__(a,b):
  if not isinstance(b,I):b=I(F(b),F(b))
  return I(a.lo+b.lo,a.hi+b.hi)
 __radd__=__add__
 def __neg__(a):return I(-a.hi,-a.lo)
 def __sub__(a,b):return a+-b
 def __mul__(a,b):
  if not isinstance(b,I):b=I(F(b),F(b))
  z=[a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi];return I(min(z),max(z))
 __rmul__=__mul__
 def __truediv__(a,b):
  if not isinstance(b,I):b=I(F(b),F(b))
  assert b.lo*b.hi>0
  return a*I(1/b.hi,1/b.lo)
 def __pow__(a,n):
  r=I(F(1),F(1))
  for t in range(n):r=r*a
  return r
 def out(a):return [str(a.lo),str(a.hi)]
def E(p):
 den=10**16;i=isqrt((1+p*p)*den**2);a=F(i,den);b=F(i+1,den)
 assert a*a<=1+p*p<b*b
 return I(a,b)
Z=E(1);one=I(F(1),F(1))
def eta_weight(k):
 e=E(k); ov=(one+(one*(1+k))/(Z*e))/2
 return one/((e+Z)**2*ov)
def h(n):
 return sum((E(p)-Z)*eta_weight(p) for p in (1-n,1+n))
a,b=h(1),h(2)
assert F(-19958,10**6)<a.lo<a.hi<F(-19957,10**6)
assert F(88113,10**6)<b.lo<b.hi<F(88115,10**6)
# E_{1+n}-E_{1-n}=4n/(E_{1+n}+E_{1-n}); triangle bound E_p<=1+|p|.
# Then the gap is at least 2n/(1+n) >= 1 for n>=1, and is <2 by E'(p)<1.
assert all(2*F(n,1+n)>=1 for n in range(1,100))
# First pressure coefficient: B_k/S_k = cos((theta1+thetak)/2)/cos((theta1-thetak)/2).
# k=0 gives 1. k=2 satisfies 0<B/S<1, and E2>E0. So derivative B_1<0.
res=dict(Delta1_rational=a.out(),Delta2_rational=b.out(),Delta1_float=[float(a.lo),float(a.hi)],Delta2_float=[float(b.lo),float(b.hi)],tangent_scale_squared=((-a)/b).out(),sideband_energy_gap_uniform_lower=1)
Path(__file__).with_name('certificate273.json').write_text(json.dumps(res,indent=2,sort_keys=True)+'\n')
print(res)
