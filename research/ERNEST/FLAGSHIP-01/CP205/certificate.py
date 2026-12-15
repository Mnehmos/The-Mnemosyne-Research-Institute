"""Exact polynomial continuity checks for the cutoff used by the driver."""
from fractions import Fraction as F
from math import comb, prod
import json
def evalpoly(x,k):
 # survival polynomial in t=(y-2)/2, from integrated beta(6,6)
 c={0:F(1)}
 for j in range(6): c[6+j]=-F(2772*(-1)**j*comb(5,j),6+j)
 return sum(v*prod(range(n-k+1,n+1))*x**(n-k) for n,v in c.items() if n>=k)
for k in range(6):
 assert evalpoly(F(0),k)==(1 if k==0 else 0)
 assert evalpoly(F(1),k)==0
for i in range(21):
 t=F(i,20)
 assert evalpoly(t,1)/2==-1386*t**5*(1-t)**5
 assert 0<=evalpoly(t,0)<=1
print(json.dumps(dict(exact_boundary_derivatives=12,exact_samples=21)))
