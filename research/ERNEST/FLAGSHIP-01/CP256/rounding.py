import json,numpy as np
from model import *
from scipy.optimize import minimize
t=json.load(open('interior.json'));W=np.array(W0); P,_=whitening(W); Wi=np.linalg.inv(P)
rng=np.random.default_rng(256);all_good=[]
for idx in [5,8]:
 arr=[z for z in t if z['idx']==idx and z['value']<0 and z['checks'][0]>0]
 x=min(arr,key=lambda z:max(0,-z['checks'][1]))
 l,y=x['l'],x['y']; c=x['c'];i0=Wi@c;i0/=np.linalg.norm(i0)
 R0=np.r_[0,np.geomspace(.0001,100000,3201)]
 Y0=np.linspace(0,y,3601)
 L=np.concatenate(radial_launch(R0,W)); B=tensor(l*(1-Y0),l*Y0,W)[0]; K=np.concatenate([L,B])
 rcon=np.max(abs(K),axis=(1,2))
 G=np.einsum('ai,kab,bj->kij',P,K,P)/rcon[:,None,None]
 Q=P.T@integral(l,y,W)@P
 def getdir(a):
  ss=np.einsum('i,kij,j->k',a,G,a)
  return ss
 for mar in [1e-3,2e-3,5e-3,1e-2]:
  w=np.unique(np.r_[np.arange(0,len(G),8),len(G)-1])
  z=i0
  for j in range(19):
   M=G[w];out=minimize(lambda z:z@Q@z,z,jac=lambda z:2*Q@z,method='SLSQP',constraints=[{'type':'eq','fun':lambda z:z@z-1,'jac':lambda z:2*z},{'type':'ineq','fun':lambda z:np.einsum('i,kij,j->k',z,M,z)-mar, 'jac':lambda z:2*np.einsum('kij,j->ki',M,z)}],options={'maxiter':230,'ftol':1e-12})
   if abs(out.x@out.x-1)>1e-7:break
   z=out.x
   scores=getdir(z)
   jj=np.argsort(scores)[:40]
   if min(scores)>mar*.95:break
   nw=np.unique(np.r_[w,jj]); 
   if len(nw)==len(w):break
   w=nw
  c=P@z
  print(idx,mar,out.fun,min(getdir(z)),out.success,c.tolist(),flush=True)
  for k in [2,3,4,5,6,7,8]:
   cr=np.round(c,k)
   u=Wi@cr;ss=getdir(u)
   val=float(u@Q@u/(u@u))
   if min(ss)>1e-5 and val<0:
    tt=dict(l=l,y=y,idx=idx,margin=mar,ndigits=k,c=cr.tolist(),value=val,min_dense=float(min(ss)))
    all_good.append(tt); print('qualified',tt,flush=True);break
json.dump(all_good,open('rounding.json','w'),indent=2)
