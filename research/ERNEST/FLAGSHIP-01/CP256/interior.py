from model import *
from scipy.optimize import minimize
import json
data=json.load(open('screen.json'))
out=[]
for idx in [5,8,51,53]:
 k=data[idx];l,y=k['l'],k['y'];W=np.array(k['W']);P,_=whitening(W);Wi=np.linalg.inv(P)
 c=k['rank1']['c']
 # Oriented same-sign h and j are imposed so a rounded point can admit a clean certificate.
 rr=np.r_[0,np.geomspace(.0001,5000,330)]
 xx=rr[:,None]**2;j=1/(xx+W**2)**2;h=W*j
 lin=np.r_[h,j]
 o=np.einsum('ki,ij->kj',lin,P);o/=np.linalg.norm(o,axis=1)[:,None]
 yy=np.linspace(0,y,430)
 LAUNCH=np.concatenate(radial_launch(rr,W));RHO=tensor(l*(1-yy),l*yy,W)[0]
 # Density restriction imposed even where local stress was already permitted to vary.
 raw=np.concatenate([LAUNCH,RHO])
 norms = np.max(abs(raw),axis=(1,2))
 Q=P.T@integral(l,y,W)@P
 C=np.einsum('ai,kab,bj->kij',P,raw,P);C=C/norms[:,None,None]
 rg=np.r_[0,np.geomspace(.0001,100000,4011)]
 dr=tensor(l*(1-np.linspace(0,y,4801)),l*np.linspace(0,y,4801),W)[0]
 dl=np.concatenate(radial_launch(rg,W))
 rng=np.random.default_rng(256+idx)
 def source(v):
  X=Wi@v;return X/np.linalg.norm(X)
 start=[source(c),source(-np.array(c)),*map(source,np.eye(len(W)))]
 for z0 in start:
  for margin in [5e-4,1e-4,1e-5]:
   def con(z):return np.r_[np.einsum('i,kij,j->k',z,C,z)-margin,o@z-1e-5]
   def cj(z):return np.r_[2*np.einsum('kij,j->ki',C,z),o]
   res=minimize(lambda z:z@Q@z,z0,jac=lambda z:2*Q@z,method='SLSQP',constraints=[{'type':'eq','fun':lambda z:z@z-1,'jac':lambda z:2*z},{'type':'ineq','fun':con,'jac':cj}],options={'maxiter':170,'ftol':9e-12})
   if min(con(res.x))>-1e-8 and abs(res.x@res.x-1)<1e-7:
    c2=P@res.x;vv=(float(np.min(np.einsum('i,kij,j->k',c2,dr,c2))),float(np.min(np.einsum('i,kij,j->k',c2,dl,c2))))
    if min(vv)>=0 or res.fun<0:
     r=dict(idx=idx,l=l,y=y,margin=margin,value=float(res.fun),checks=vv,c=c2.tolist());out.append(r);print(r,flush=True)
  json.dump(out,open('interior.json','w'),indent=2)
