"""Exact local six-boost slow-frequency crossing outside CP216's D range."""
import json
from slopes import m, rad,sc,prod,sqrt,add,f,inv,momentum
rows=[]
for k0 in (2**16,2**20,2**26,2**32,2**40):
 k=m.mpf(k0);r=rad(3);ri=inv(r);v=sc(prod(sqrt(add(f(1),sc(ri,-2))),ri),k)
 rho=k**(m.mpf(2)/3);E=v[0]-rho;d0=rho**2/(2*E)
 def G(d):
  h=v[0]+d
  p,P=momentum(v,h)
  return h-P-E
 a,b=d0/2,2*d0
 v0,v1=G(a),G(b)
 assert v0>0>v1
 for _ in range(88):
  x=(a+b)/2
  if G(x)>0:a=x
  else:b=x
 d=(a+b)/2;rel=(d-d0)/d0
 assert abs(G(d))/rho<m.mpf('1e-23')
 rows.append(dict(k=k0,rho_over_sqrtk=float(rho/m.sqrt(k)),delta0=float(d0),relative_corrected_shift=float(rel),
       endpoint_ratios=[float(v0/rho),float(v1/rho)],final_residual_over_rho=float(abs(G(d))/rho)))
print(json.dumps(rows,indent=2))
