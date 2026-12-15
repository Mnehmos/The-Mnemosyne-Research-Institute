"""Rational proof-identity regressions, independent of floating point Hankels."""
from fractions import Fraction as F
from math import factorial
import json
def main():
 checks=0; derivative_checks=0; adjacent=0
 def a(k,j):
  return F(factorial(k+j),2**j*factorial(j)*factorial(k-j)) if 0<=j<=k else F(0)
 for k in range(1,101):
  for j in range(k+2):
   assert a(k-1,j)==a(k,j)+(j-1-k)*a(k,j-1)
   adjacent+=1
  L=k*(k+1)
  R=F(1); total=0
  for j in range(k+4):
   assert total==j*(j*j-1)//3
   assert 0<=1-R<=F(total,L)
   R*=max(F(0),1-F(j*(j+1),L))
   total+=j*(j+1)
   checks+=1
 for a in (F(1,20),F(1,5),F(9,20),F(1,2),F(7,10),F(9,10),F(19,20),F(999,1000)):
  rho=1-a*a; w=1/a; Dw=-rho/a**3
  assert 1-1/w+Dw/(w*w)==1-1/a
  assert 1/a-1==rho/(a*(1+a))
  derivative_checks+=1
 print(json.dumps(dict(product_envelopes=checks,binomial_derivative_identities=derivative_checks,adjacent_coefficients=adjacent)))
if __name__=='__main__': main()
