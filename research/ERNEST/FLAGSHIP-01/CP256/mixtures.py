from model import *
import cvxpy as cv
import json
def actual_rho(rr,tt,W):
 x,z=wm(np.asarray(rr)**2,tt,W)
 g=x+z*z
 J=g**-2;H=z*J; Jx=-2*g**-3;Hx=z*Jx
 return 48*S(H,J).real+32*x[...,None]*(S(H,Jx)-S(J,Hx)).real
def build(l,y,cap,slack,stages=7):
 W=np.array(W0);P,_=whitening(W)
 Q=P.T@integral(l,y,W,216)@P
 R=np.r_[0,np.geomspace(.0001,10000,540)]
 y0=l*y
 r=np.r_[0,np.geomspace(.01,max(18,l*1.5),121)]
 t=np.linspace(0,y0*1.004,201)
 big=actual_rho(r[None,:],t[:,None],W).reshape(-1,len(W),len(W))
 mr=np.geomspace(.06,24,33)
 cons=[*np.concatenate(radial_launch(R,W))]
 if cap is not None:cons.extend([cap*energy(W)-mass_proxy(o,W) for o in mr])
 cons0=np.asarray(cons)
 scl1=np.maximum(np.max(np.abs(big),axis=(1,2)),1e-100)
 scl2=np.maximum(np.max(np.abs(cons0),axis=(1,2)),1e-100)
 A=np.einsum('ai,kab,bj->kij',P,big/scl1[:,None,None],P)
 B=np.einsum('ai,kab,bj->kij',P,cons0/scl2[:,None,None],P)
 n=len(W); X=cv.Variable((n,n),symmetric=True)
 fs=cv.vec(X,order="C")
 g=np.unique(np.r_[np.arange(0,len(t),9)[:,None]*len(r)+np.arange(0,len(r),5)[None,:],[len(A)-1]].ravel()) if False else np.unique(np.r_[(np.arange(0,len(t),9)[:,None]*len(r)+np.arange(0,len(r),5)[None,:]).ravel(),len(A)-1])
 for k in range(stages):
  # Include all launch sample constraints, plus adaptively choose worst offenders on slab.
  C=np.r_[B,A[g]]
  nrm=np.linalg.norm(C,axis=(1,2))
  C=C/nrm[:,None,None]
  ps=[X>>0,cv.trace(X)==1,C.reshape(-1,n*n)@fs>=slack/nrm]
  prob=cv.Problem(cv.Minimize(cv.sum(cv.multiply(Q,X))),ps)
  try:val=prob.solve(solver='CLARABEL',tol_gap_abs=2e-9,tol_feas=1e-9,max_iter=150)
  except cv.error.SolverError:return {'state':'solverfail','l':l,'y':y,'cap':cap,'slack':slack}
  if X.value is None:return {'state':prob.status,'l':l,'y':y,'cap':cap,'slack':slack}
  sc=np.einsum('kij,ij->k',A,X.value)
  bsc=np.einsum('kij,ij->k',B,X.value)
  if min(sc)>slack*.95:
   break
  jj=np.argpartition(sc,min(350,len(sc)-1))[:350]
  gg=np.unique(np.r_[g,jj]);g=gg
 s,V=np.linalg.eigh(X.value)
 inds=np.argmin(sc)
 out={'state':prob.status,'l':l,'y':y,'cap':cap,'slack':slack,'min_slab_scaled':float(min(sc)),'min_initial_scaled':float(min(bsc)),'value':float(val),'rank_spectrum':s.tolist(),'worst':[float(r[inds%len(r)]),float(t[inds//len(r)])]}
 if val<0 and min(sc)>0 and min(bsc)>0:
  C=(P@V)*np.sqrt(np.maximum(s,0))
  out['c_by_column']=C.tolist()
 return out
if __name__=='__main__':
 import warnings;warnings.filterwarnings('ignore')
 out=[]
 for l,y in [(3.,.4),(11.,.4),(4.,.45),(5.,.38),(6.,.45),(8.,.4),(9.,.4)]:
  for cap in [None,1.5]:
   for slack in [1e-4,.001]:
    a=build(l,y,cap,slack);out.append(a); print({k:v for k,v in a.items() if k!='c_by_column'},flush=True)
  json.dump(out,open('mixtures.json','w'),indent=2)
