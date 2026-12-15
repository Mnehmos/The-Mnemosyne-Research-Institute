"""Exact check of positive Hankel modulus identity through 100 orders."""
from fractions import Fraction as Q
from math import factorial
import json
def coeff(l):
 v=[Q(1)]
 for j in range(1,l+1):v.append(v[-1]*Q((l+j)*(l-j+1),2*j))
 A=[Q(0)]*(2*l+1)
 # (i/z)^j (-i/z)^m. Odd terms cancel pairwise; compute even powers exactly.
 for j in range(l+1):
  for m in range(l+1):
   if (j+m)%2==0:A[j+m]+=v[j]*v[m]*(-1)**((j+m)//2+m)
 B=[Q(factorial(2*j),factorial(j)**2)*Q(factorial(l+j),factorial(l-j))/4**j for j in range(l+1)]
 assert A[::2]==B
 for j in range(1,l+1):
  assert B[j]==B[j-1]*Q(2*j-1,2*j)*(l*(l+1)-j*(j-1))
  assert B[j]<=Q(factorial(2*j),factorial(j)**2)*(Q(l*(l+1),4)**j)
for L in range(101):coeff(L)
print(json.dumps(dict(checked_orders=[0,100],coefficient_identity=True,positive_polynomial=True,largest_convolution_terms=10201),indent=2))
