"""Decimal verification of leading phase gaps and their two regime sizes."""
from decimal import Decimal as D, localcontext
import json
with localcontext() as c:
 c.prec=85
 out=[]
 for k in [D(96),D(384),D(6144)]:
  for rho in [D(0),D(4),k.sqrt()/2]:
   v=k/D(27).sqrt()-rho
   u=(1+rho)**(D(1)/3)
   for side in [-1,0,1]:
    e=v+side*u
    for p10 in '-1 0 1 3 8 15 25'.split():
     delta=max(8*u,k*D(10)**D(p10))
     eh=v+delta
     p=(delta*(2*v+delta)).sqrt()
     gap=(2*e*delta-(e-v)**2)/(p+delta-(e-v))
     unstab=p-(eh-e)
     relative=abs(unstab-gap)/gap
     test=gap/(k*(delta/(k+delta)).sqrt())
     assert relative<D('1e-56') and test>D('.07')
     out.append(dict(k=int(k),rho=str(rho),side=side,max_E_h_over_k=float(eh/k),normalized_gap=float(test),gap_over_Eh=float(gap/eh),absolute_relative_decimal_agreement=float(relative)))
 print(json.dumps(dict(N=len(out),min_normalized_gap=min(r['normalized_gap'] for r in out),max_relative_agreement=max(r['absolute_relative_decimal_agreement'] for r in out),high=[o for o in out if o['max_E_h_over_k']>1e24]),indent=2))
