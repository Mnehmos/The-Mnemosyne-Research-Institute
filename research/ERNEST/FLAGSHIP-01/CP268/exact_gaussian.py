"""Rational interval certificates for the actual finite Gaussian witnesses."""
from fractions import Fraction as F
from math import comb,factorial
import json
def certify(om,b,N=85):
 n=4*om*om;dim=n+2;B=b*b
 L=factorial(N);den=b*B**N*L
 # exp(i*j/b²) truncated at order N on a common denominator.
 coef=[B**(N-k)*(L//factorial(k)) for k in range(N+1)]
 def horner(z):
  y=0
  for c in reversed(coef):y=y*z+c
  return y
 M=[[(2*om*b+i+j)*horner(i*j)for j in range(dim)] for i in range(dim)]
 z=F((n+1)**2,B)
 assert z<1
 # The ratio of consecutive remainder terms is <1/2.
 err=2*(2*om+2*F(n+1,b))*z**(N+1)/factorial(N+1)
 def w(k):return [(-1)**(k-i)*comb(k,i) if i<=k else 0 for i in range(dim)]
 def elem(a,b):
  x,y=w(a),w(b)
  mean=F(sum(xi*yj*v for xi,r in zip(x,M) for yj,v in zip(y,r)),den)
  e=err*(1<<(a+b))
  return mean-e,mean+e
 U,V,W=elem(n,n),elem(n,n+1),elem(n+1,n+1)
 assert min(U[0],V[0],W[0])>0 and V[0]**2>U[1]*W[1]
 # Bit lengths and a rational lower bound for the determinant margin.
 margin=V[0]**2/(U[1]*W[1])-1
 lower=(margin*10**7).__floor__()
 assert lower>0 and lower*F(1,10**7)<=margin
 return dict(floor=om,denominator_step=b,n_modes=dim,polynomial_order=N,det_negative=True,margin_floor_1e7=lower)
A=[certify(o,B) for o in (1,2,3) for B in (500000,1000000)]
json.dump(A,open('exact_gaussian.json','w'),sort_keys=True,indent=2)
print('Six exact rational interval certificates passed for finite matrices.')
print(A)
