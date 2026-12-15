"""One packet, two crossings: do not conflate negative means with simultaneity."""
import json
import numpy as np
from scipy.linalg import eigh
from verify import rule,gate,matrix,packet,expectation
out=[]
p,pw=rule(160,.01,20)
for T in [.15,.4,.8,1.25]:
 t,tw=gate(160,T)
 for k in [-1,1]:
  B=matrix(p,pw,t,tw,kap=k,eps=1)
  Z=matrix(p,pw,t,tw,kap=k,eps=-1)
  assert np.max(abs(B-Z.conj()))<2e-13
  H=((B+Z)/2).real
  bb=[]
  for a in [.5,1.,1.5,2.5,4.,6.,9.]:
   for b in [1.,1.5,2.5,4.,6.,9.,12.]:
    if b<=a:continue
    for w in [.18,.35]:
     F=np.array([packet(p,(a,b,0,w,0)),packet(p,(b,a,0,w,0))]).T*np.sqrt(pw[:,None])
     G=F.T@F
     if np.linalg.det(G)<1e-10:continue
     e,z=eigh(F.T@H@F,G)
     if abs(z[0,0])>1e-8:bb.append((e[0],(a,b,0,w,z[1,0]/z[0,0])))
  _,params=min(bb,key=lambda x:x[0])
  # Readable rational amplitude ratios, frozen before final direct evaluation.
  params=(*params[:4],round(params[-1],2))
  a=expectation(params,24,144,kap=k,eps=1,T=T)
  b=expectation(params,48,288,kap=k,eps=1,T=T)
  c=expectation(params,48,288,kap=k,eps=-1,T=T)
  d=expectation(params,48,288,kap=k,eps=1,moving=False,T=T)
  assert abs(a['mean']-b['mean'])<5e-13
  assert abs(b['mean']-c['mean'])<5e-13
  out.append(dict(T=T,k=k,params=params,outgoing=b,ingoing=c,coarse=a,
                  static_plus=d,refine_delta=abs(a['mean']-b['mean'])))
print(json.dumps(out,indent=2))
