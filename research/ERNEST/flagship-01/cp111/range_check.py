"""Trace geometry falsifier for positive-kernel screened initial data."""
import json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from evolve import eos,rt
from initial import example
def integral(L,dc,ds,z='switch'):
    def f(y):
       D=dc*(1-y*y)
       return y*np.exp(-L*y)*(D-3*eos(D,ds,z)[0])
    return quad(f,0,1,epsabs=4e-14,epsrel=1e-12)[0]
d=.05
rows=[]
for D in [.13,.15,.18,.205,.225,.25,.30]:
  ytr=np.sqrt(1-2.512862417252339*d/D)
  q=integral(0,D,d)
  a=dict(D=D,y_trace=ytr,thin_sign=q,central_trace=D-3*eos(D,d,'switch')[0])
  if q>0:
    L=brentq(lambda L:integral(L,D,d),0,120,xtol=2e-12)
    gate=quad(lambda y:y*(ytr-y)*np.exp(-L*y)*
       (D*(1-y*y)-3*eos(D*(1-y*y),d,'switch')[0]),0,1,epsabs=3e-14)[0]
    # At the root I'=int (ytr-y)*w(y)*tau(y) and both signs force it negative.
    assert gate<0 and integral(L*.97,D,d)>0>integral(L*1.03,D,d)
    a.update(root_L=L,derivative_at_zero=gate)
    if D==.18:
      a['nearby_slices']=[]
      for p in [.92,1.08,1.30]:
        r=example(D,d,L*p,.14,'switch')
        b=(L*p)**2*integral(L*p,D,d)/rt
        assert abs(r['phi0']-b)<1e-10
        a['nearby_slices'].append(r)
  rows.append(a)
thin_root=brentq(lambda x:-x*x/2+2*((x+1)*np.log1p(x)-x),3.,6.)
assert abs(integral(0,d*thin_root,d))<1e-13
with open('range.json','w') as f:json.dump(dict(thin_root=thin_root,rows=rows),f,indent=2)
print('thin sign density',thin_root,d*thin_root)
for r in rows:
 print(r['D'],r.get('root_L'),r['thin_sign'])
for q in rows[2]['nearby_slices']:
 print(q['L'],q['phi0'],q['max_initial_compactness'],q['min_outgoing'])
