from fractions import Fraction as F
import json
C=(1,2,3);A=(-2,9,-6);B=F(1,64);H=F(1,252)
def bounds(n):
 m=sum(a*F(c)**n for a,c in zip(A,C));r=F(0);i=F(0)
 for a,c in zip(A,C):
  l,v=F(c)-B,F(c)+B
  b=max(l**n,v**n)
  diff=max(abs(l**n-F(c)**n),abs(v**n-F(c)**n))
  r+=abs(a)*(diff+b*(v*H)**2/2)
  i+=abs(a)*b*v*H
 return m,r,i
out={}
for j,k in [(0,1),(-1,-2)]:
 p,ep,ip=bounds(j);m,em,im=bounds(k)
 assert p-ep>0 and m+em<0
 z=(p-ep)*(m+em)+ip*im
 assert z<F(-1,20)
 out[f'{j}_{k}']=dict(upper_exact=str(z),upper=float(z),
  errors=[[str(q) for q in bounds(n)] for n in (j,k)])
Umin=1/(2*(F(3)+B)); Umax=1/(2*(1-B))
width=sum(1/(2*(F(c)-B))-1/(2*(F(c)+B)) for c in C)
ratio=width*Umax/(3*Umin) # pi>3, energy moment>=Umin
assert ratio < F(1,40)
out["near_center_prefix_fraction_lower"]={"exact":str(F(1,2)-ratio),"decimal":float(F(1,2)-ratio)}
print(json.dumps(out,indent=2))
