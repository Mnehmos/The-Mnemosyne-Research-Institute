"""Exact rational existence certificate for the two real continuum ratios."""
import json
from pathlib import Path
from math import factorial,comb,prod
from fractions import Fraction as Q
out={}
for q in (8,10):
 n=2;k=q-2;a=Q(6,25)
 # E_ref-E_low > 1, since E_ref^2-(E_low+1)^2 >0.
 # Bound E_low above by integer ceil(sqrt(...)) (q=8=>6, q=10=>6);
 # sharpen q=8 bound to 11/2 so E_ref>13/2, E_low<11/2.
 upper=Q(11,2) if q==8 else Q(6)
 assert upper**2>=n*(2*q-n) and (1+upper)**2<4*(2*q-4)
 # |C_l|^2 is the reference upper-component asymptotic coefficient squared.
 c2=Q(k*factorial(n),factorial(q+k))*(Q(factorial(q+k),factorial(q))*comb(q,k))**2
 lower_exp=sum((a*k*k)**j/factorial(j) for j in range(17))
 left=Q(3,2*k*k)*lower_exp*prod(j+k for j in range(1,q+1))**2/c2
 # RHS after multiplying by the low-packet squared normalization.
 # E(p)−E_r≤q+|p| and (p²+k²)^−2≤k^−4.
 p=[1]
 for j in range(1,q+1):
  z=[0]*(len(p)+1)
  for m,c in enumerate(p):z[m]+=j*j*c;z[m+1]+=c
  p=z
 even=Q(4) # sqrt(pi/a)<4 from pi<22/7 and a=6/25.
 assert Q(22,7)/a<16
 right=Q()
 for m,c in enumerate(p):
  right+=c*(q*even+Q(factorial(m))/a**(m+1))
  even*=Q(2*m+1,2)/a
 right/=k**4
 assert left>right
 out[q]=dict(gap_lower=1,left_lower=str(left),right_upper=str(right),certified_margin_ratio_lower_floor=int(left/right))
Path('certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
