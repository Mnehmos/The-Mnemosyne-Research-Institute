"""Exact polynomial and power-count checks (not a substitute for the operator proof)."""
from fractions import Fraction as Q
from math import factorial
import json
total=0
for k in [1,2,3,8,16,40,96]:
 for z in [Q(k*k,8),Q(k*k),Q(8*k*k)]:
  V=Q(k*(k+1),2)/z
  def coeff(l,j):
   h=Q(1)
   for n in range(j):h*=Q(l*(l+1)-n*(n+1),2)/z
   return h/factorial(j)
  for j in range(1,k+1):
   a,b=coeff(k,j),coeff(k-1,j)
   assert 0<=b<=a<=V**j/factorial(j)
   assert a-b<=Q(k)/z*V**(j-1)/factorial(j-1)
   total+=1
# N=2 integrations by parts in the cross kernel and P=A*k**2.
# Lower defect exponents: 1/P, k**2/P**2, k/P**2.
expo=[q-2*r for q,r in [(0,1),(2,2),(1,2)]]
assert expo==[-2,-2,-3]
print(json.dumps(dict(exact_coefficient_checks=total,k_exponents=expo),indent=2))
