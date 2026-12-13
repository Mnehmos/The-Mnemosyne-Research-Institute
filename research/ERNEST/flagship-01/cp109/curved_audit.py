"""Weak-history diagnostic comparing flat and curved past, without nonlinear future."""
import json,numpy as np
from history import prep
from curved import curved_prep
rows=[]
for C in [.03,.18]:
 for T,h in [(12.,.03),(22.,.019)]:
  H,phi,Pi,r=curved_prep(C,2.,T,h)
  _,_,f,dp,_,_=prep(C,2.,24.,.021,.021)
  x=np.linspace(0,3,751)
  A=np.array([phi(x),Pi(x),phi(x,1)]); B=np.array([f(x),dp(x)+H.speed(x)*f(x,1),f(x,1)])
  r['rel_to_flat']=np.sqrt(np.sum((A-B)**2*x*x)/np.sum(B*B*x*x))
  rows.append(r);print(r,flush=True)
json.dump(rows,open('curved-audit.json','w'),indent=2,default=float)
