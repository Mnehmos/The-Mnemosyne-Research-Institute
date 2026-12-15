"""Numerical stress of the independently summed proof envelopes, not exact stress."""
import json, math
import numpy as np
def dyads(lo,hi):
 return [2.**i for i in range(int(math.floor(math.log2(lo))),int(math.ceil(math.log2(hi)))+1)]
def sbox(k,u,s,t,comp=False):
 h=min(math.sqrt(u/k),s/math.sqrt(k*u));Xi=h*math.sqrt(k*s)
 p=math.sqrt(k*t); z=h*p
 if comp:
  # Integral on both signs of energy difference, exact elementary integrals evaluated numerically analytically.
  # int_0^inf (1+y)^(-5)dy=1/4; y^2 term=1/12.
  slope=math.sqrt(k/s)
  return ((k*s)**(-.5))*(.5/(h*slope)+1./(6*s*h*h*slope**3))
 # Full O(t) partner volume with a harmless unit envelope prefactor.
 return (1+h*t)*(t/(math.sqrt(k)*(s*t)**.25))*(1+z)**(-5)
def check(k,D):
 Q=dyads(1,k*2);rows=[];worst_ratio=0.;worst_reverse=0.
 # Stress near q=rho, tuned offsets, and both high tails.
 E=np.unique(np.r_[np.linspace(-D,0,42),-np.geomspace(.1,D,32),np.geomspace(.01,32*k,54),0])
 for e in E:
  total=fwd=rev=0.; shells=[]
  for u in Q:
   q0=0 if u==1 else u/2;q1=3*u
   lo=max(4*u**(1/3),e+q0)
   hi=min(20*k,e+q1)
   if lo>hi:continue
   val=0.
   for own in dyads(lo,hi):
    if own<lo/2 or own>hi:continue
    h=min(math.sqrt(u/k),own/math.sqrt(k*u))
    v=sbox(k,u,own,own,True)+sbox(k,u,own,own)
    vs=vb=0.
    for s in dyads(4*u**(1/3),20*k):
     if s>=4*own:
      vv=sbox(k,u,own,s);vs+=vv
     if 4*s<=own:
      vv=sbox(k,u,s,own);vb+=vv
    worst_ratio=max(worst_ratio,(v+vs+vb)*k*h);worst_reverse=max(worst_reverse,vb*k*h)
    val+=v+vs+vb
    fwd+=vs;rev+=vb
   total+=val;shells.append(val)
  B=k**(-.5)*(1+D)**(1/6)
  rows.append(dict(e=float(e),scaled=total/B,forward_noncomp=fwd/B,reverse_noncomp=rev/B,max_shell=max(shells,default=0.)/B))
 return dict(k=k,D=float(D),N=len(rows),max_scaled=max(r['scaled'] for r in rows),
    max_forward_noncomp=max(r['forward_noncomp'] for r in rows),max_reverse_noncomp=max(r['reverse_noncomp'] for r in rows),
    worst_local_row_ratio=worst_ratio,worst_local_reverse_ratio=worst_reverse,
    peak=max(rows,key=lambda x:x['scaled']))
out=[check(k,z*np.sqrt(k)) for k in (96,512,4096,2**20,2**32) for z in (.3,1.)]
assert max(r['max_scaled'] for r in out)<20
print(json.dumps(out,indent=2))
