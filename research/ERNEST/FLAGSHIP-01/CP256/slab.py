from model import *
import cvxpy as cv
import json
W=np.array(W0);P,_=whitening(W)
def sample(l,y,scope,scale=1):
 # Coordinates recorded as rational decimal strings to allow exact replay.
 rayY=np.unique(np.r_[np.linspace(0,y,98),y])
 t0=l*y
 if scope=='ray':rg=[];ts=[];pts=[]
 else:
  rmax=l if scope=='interior' else (l*(1-y)/4)
  rg=np.unique(np.r_[np.geomspace(.02,rmax,26*scale),[.02,.05,.1,.2,.3,.4,.5,.75,1.0,rmax]])
  ts=np.unique(np.r_[np.linspace(t0/120,t0,18*scale),t0])
  pts=[(float(r),float(t)) for r in rg for t in ts if r<=rmax]
 ycases=[['rho',float(z)] for z in rayY]
 ypos=tensor(l*(1-rayY),l*rayY,W)[0]
 offcases=[['slab_rho',[float(r),float(t)]] for r,t in pts]
 arr=np.array(pts)
 if len(pts): A=np.concatenate([ypos,tensor(arr[:,0],arr[:,1],W)[0]])
 else:A=ypos
 return ycases+offcases,A
def solve(l,y,scope):
 keys,A=sample(l,y,scope)
 Q=P.T@integral(l,y,W,260)@P
 X=cv.Variable((len(W),len(W)),symmetric=True)
 raw=np.einsum('ai,kab,bj->kij',P,A,P);nrm=np.linalg.norm(raw,axis=(1,2)); C=raw/nrm[:,None,None]; n=len(W)
 ps=[X>>0,cv.trace(X)==1,C.reshape(-1,n*n)@cv.vec(X,order='C')>=0]
 p=cv.Problem(cv.Minimize(cv.sum(cv.multiply(Q,X))),ps)
 p.solve(solver='CLARABEL',tol_gap_abs=8e-10,tol_feas=1e-10,tol_gap_rel=8e-10,max_iter=220)
 if X.value is None:return {'scope':scope,'l':l,'y':y,'status':p.status}
 z=np.maximum(ps[2].dual_value,0)
 al=sorted([(float(v),label,float(v/norm)) for label,v,norm in zip(keys,z,nrm) if v>1e-8],reverse=True)
 e=float(np.linalg.eigvalsh(Q-np.einsum('k,kij->ij',z,C))[0])
 return dict(scope=scope,l=l,y=y,status=p.status,lower_bound_diag=e,upper_bound_diag=float(p.value),constraints=len(C),dual=al,rank_eig=np.linalg.eigvalsh(X.value).tolist())
if __name__=='__main__':
 out=[]
 for l,y in [(3.,.4),(11.,.4),(21.64,22/45),(4.,.45),(5.,.38),(6.,.45),(8.,.4),(9.,.4),(12.,.42)]:
  for scope in ['ray','inner','interior']:
   r=solve(l,y,scope);out.append(r);print(l,y,scope,r.get('lower_bound_diag'),r.get('upper_bound_diag'),len(r.get('dual',[])),flush=True)
  json.dump(out,open('slab.json','w'),indent=2)
