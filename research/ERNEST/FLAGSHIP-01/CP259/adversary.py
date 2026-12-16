"""Screen proposed PSD Gram matrices away from collocation points."""
import json
import numpy as np
from scipy.linalg import eigh
from prior import model
from mass import W
from fractions import Fraction as F
from prior.exact import exact_rho,exact_launch

rows=__import__('loadrows').loadrows();w=np.array(list(map(float,W)))
rgrid=np.logspace(-2.7,2.32,640)
rmesh=np.unique(np.r_[np.geomspace(.015,3,161),np.geomspace(3.01,40,60)])
def examine(x):
 l=float(x['l']);end=float(x['y'])*l
 P,Q=model.radial_launch(rgrid,w)
 T=np.linspace(0,end,181)
 R,To=np.meshgrid(rmesh,T,indexing='ij')
 A=model.tensor(R,To,w)[0]
 G=np.asarray(x['numeric_gram']); eig,V=eigh((G+G.T)/2)
 U=V[:,eig>max(eig)*1e-10]*np.sqrt(eig[eig>max(eig)*1e-10])
 U=np.round(U,9)
 G=U@U.T
 val=lambda A:np.sum(A*G,axis=(-2,-1))
 ps,qs,ds=val(P),val(Q),val(A)
 ix=np.unravel_index(np.argmin(ds),ds.shape)
 rr=F(format(R[ix],'.12g')); tt=F(format(To[ix],'.12g'))
 GG=[[sum(F(str(a))*F(str(b))for a,b in zip(U[j],U[k])) for k in range(len(w))]for j in range(len(w))]
 def exacttrace(H):return sum(H[j][k]*GG[j][k] for j in range(len(w))for k in range(len(w)))
 dp=exacttrace(exact_rho(rr+tt,tt/(rr+tt),W))
 p=F(format(rgrid[np.argmin(ps)],'.12g'))
 q=F(format(rgrid[np.argmin(qs)],'.12g'))
 r0=exacttrace(exact_launch(p,W,'pt0'))
 r1=exacttrace(exact_launch(q,W,'q0'))
 return dict(l=x['l'],y=x['y'],mode=x['mode'],exact_neg_check_rho=[str(rr),str(tt),float(dp),bool(dp<0)],exact_launch_pt=[str(p),float(r0),bool(r0<0)],exact_launch_q=[str(q),float(r1),bool(r1<0)],rounded_U=U.T.tolist())
out=[]
for l,y in [('3','.30'),('5','.38'),('8','.30'),('11','.27')]:
 for x in rows:
  if x['l']==l and x['y']==y and x['mode']=='onray':
   a=examine(x);out.append(a);print({k:v for k,v in a.items()if k!='rounded_U'})
json.dump(out,open('adversaries.json','w'),indent=2,sort_keys=True)
