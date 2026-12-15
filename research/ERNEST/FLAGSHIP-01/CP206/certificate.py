"""Rational checks for the partition and dyadic-scale exponents."""
from fractions import Fraction as Q
import json

def f(u):
 if u<=1:return Q(1)
 if u>=2:return Q(0)
 v=u-1
 return 1-126*v**5+420*v**6-540*v**7+315*v**8-70*v**9

n=0
for J in range(1,12):
 for i in range(-32,257):
  s=Q(i,16); a=Q(1,8)
  V=[f(s/a)]+[f(s/(a*2**(j+1)))-f(s/(a*2**j)) for j in range(J)]+[1-f(s/(a*2**J))]
  assert sum(V)==1 and min(V)>=0
  for j in range(J):
   if V[j+1]!=0: assert a*2**j<=s<=a*2**(j+2)
  n+=1
# powers in vector order k, small scale sigma, scale ratio R: kernel*volume*IBP
def add(*vec):return tuple(sum(col) for col in zip(*vec))
vol=(1,2,1); gain=(-4,-6,-2)
der=add((-1,Q(-3,2),Q(-1,4)),vol,gain)
freq=add((0,Q(1,2),Q(3,4)),vol,gain)
assert der==(-4,Q(-11,2),Q(-5,4))
assert freq==(-3,Q(-7,2),Q(-1,4))
# Extract 1/(k sigma), and then K=k sigma^(3/2) to the declared power.
assert add(der,(1,1,0))==(-3,Q(-9,2),Q(-5,4))
assert add(freq,(1,1,0))==(-2,Q(-5,2),Q(-1,4))
assert add(freq,(1,1,0),(2,3,0))==(0,Q(1,2),Q(-1,4))
print(json.dumps(dict(exact_partition_checks=n,dyadic_error_identities=5)))
