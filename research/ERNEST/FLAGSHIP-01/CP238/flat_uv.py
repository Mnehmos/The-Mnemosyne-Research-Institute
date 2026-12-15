import json,numpy as np
from pathlib import Path
from scipy.optimize import brentq
def test(L,s,E,target,N):
 k=np.arange(1,N+1)*np.pi/L;C=1/np.sqrt(16*np.pi*L)
 a=C*np.sin(k*s)/np.sqrt(k);b=C*(np.sin(k*s)/(k*s)-np.cos(k*s))/np.sqrt(k)
 ua,va=k*a,k*b
 q,_=np.linalg.qr(np.array([ua,va]).T,mode='reduced')
 u=a-q@(q.T@a);v=b-q@(q.T@b)
 x=u/np.linalg.norm(u)+v/np.linalg.norm(v);x/=np.linalg.norm(x)
 h=(a@x)*ua+(b@x)*va; h/=np.linalg.norm(h)
 def both(theta):
  z=np.cos(theta)*x+np.sin(theta)*h
  aa,bb=a@z,b@z
  return 4*E/s**2*(aa*(ua@z)+bb*(va@z)),4*E*aa*bb
 eps=1e-5
 while both(-eps)[0]>target or both(eps)[0]<target:
  eps*=2
  assert eps<.35
 t=brentq(lambda theta:both(theta)[0]-target,-eps,eps,xtol=1e-16)
 d,Q=both(t)
 assert abs(d-target)<2e-8
 ap=C*np.sqrt(k)*np.cos(k*s)
 bp=C*np.sqrt(k)*np.sin(k*s)+C*np.cos(k*s)/(s*np.sqrt(k))-C*np.sin(k*s)/(s*s*k**1.5)
 z=np.cos(t)*x+np.sin(t)*h
 Bb=2*((b@z)*(ap@z)-(a@z)*(bp@z))*E
 d2=-2*Bb/s**2+2*Q/s**3
 assert abs(d-d2)<1e-7
 return dict(L=L,s=s,E=E,N=N,target=target,theta=t,rho=d,rho_source=d2,Q_over_E=Q/E,
 orth=float(np.linalg.norm(q.T@x)),theta_scaled=t*N*np.sqrt(np.log(N)))
out=[]
for s in [1.7,2.0,2.4]:
 for target in [0.,.12,.22]:
  for N in [256,1024,4096,16384,65536,262144]:
   out.append(test(36,s,19.5,target,N))
Path('flat_uv.json').write_text(json.dumps(out,indent=1)+'\n')
for s in [1.7,2.0,2.4]:
 vals=[x for x in out if x['s']==s and x['target']==.22]
 vv=np.array([x['Q_over_E'] for x in vals]);xx=np.log([x['N'] for x in vals])
 print(s,vv.tolist(),np.diff(vv)[-1]/np.diff(xx)[-1],1/(16*np.pi*np.pi))
