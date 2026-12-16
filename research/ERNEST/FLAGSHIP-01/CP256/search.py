import json,sys
import numpy as np
from scipy.optimize import minimize
from model import *
import cvxpy as cv
def test(l,y,W,mode,cap=None,cone='CLARABEL',dense=False):
 n=len(W);P,e=whitening(W)
 w=lambda x:np.einsum('ai,...ab,bj->...ij',P,x,P)
 z=lambda x:x/np.maximum(np.linalg.norm(x,axis=(-2,-1))[...,None,None],1e-100)
 Q=w(integral(l,y,W,216))
 rg=np.r_[0,np.geomspace(.003,100,201 if dense else 75)]
 yy=np.unique(np.r_[np.linspace(0,y,251 if dense else 81),np.linspace(max(0,.45),min(y,.505),125 if dense else 77),y])
 L=np.concatenate(radial_launch(rg,W)); rho=tensor(l*(1-yy),l*yy,W)[0]
 A=[]; names=[]
 if 'L' in mode:
  A.extend(L);names.extend([['pt0',float(r)] for r in rg]+[['q0',float(r)] for r in rg])
 if 'D' in mode:
  A.extend(rho);names.extend([['rho',float(t)] for t in yy])
 if cap is not None:
  mr=np.geomspace(.065,20,31 if dense else 21)
  A.extend([cap*energy(W)-mass_proxy(r,W) for r in mr]);names.extend([['cap',float(r)] for r in mr])
 A=np.array(A); raw=w(A); nr=np.maximum(np.linalg.norm(raw,axis=(1,2)),1e-100); C=raw/nr[:,None,None]
 x=cv.Variable((n,n),symmetric=True)
 cm=C.reshape(-1,n*n)@cv.vec(x,order='C')
 ps=[x>>0,cv.trace(x)==1,cm>=0]
 prob=cv.Problem(cv.Minimize(cv.sum(cv.multiply(Q,x))),ps)
 opts={'tol_gap_abs':2e-10,'tol_feas':3e-11,'tol_gap_rel':2e-10,'max_iter':180} if cone=='CLARABEL' else {'eps':2e-7,'max_iters':21000}
 try:val=prob.solve(solver=cone,**opts)
 except cv.error.SolverError:return {'state':'solver_error','l':l,'y':y,'W':list(W),'mode':mode,'cap':cap}
 out={'state':prob.status,'l':l,'y':y,'W':list(W),'mode':mode,'cap':cap,'value':val,'energy_condition':e[-1]/e[0],'n_constraints':len(C),'cone':cone}
 if x.value is None:return out
 s,V=np.linalg.eigh(x.value)
 out['eigenvalues']=s.tolist()
 out['min_constraints']=float(np.min(cm.value))
 dual=ps[2].dual_value
 out['dual_sparse']=[[key,float(dd/nn)] for key,dd,nn in zip(names,dual,nr) if dd>1e-10]
 out['rounded_dual_margin']=float(np.linalg.eigvalsh(Q-np.einsum('k,kij->ij',np.maximum(dual,0),C))[0])
 out['numerical_dual_rank']=int(np.sum(dual>1e-7))
 out['rank1']=None
 if val<0 and cone=='CLARABEL':
  starts=[V[:,-1],V[:,-2],V[:,-1]+V[:,-2]]
  P_inv=np.linalg.inv(P);u=P_inv@np.eye(n)[min(2,n-1)];starts.append(u)
  if len(W)==8 and np.max(abs(W-W0))<1e-10:starts.append(P_inv@C0)
  def con(z):return np.einsum('i,kij,j->k',z,C,z)-1e-9
  def cj(z):return 2*np.einsum('kij,j->ki',C,z)
  zz=[]
  for z0 in starts:
   res=minimize(lambda z:z@Q@z,z0/np.linalg.norm(z0),jac=lambda z:2*Q@z,method='SLSQP',constraints=[{'type':'eq','fun':lambda z:z@z-1,'jac':lambda z:2*z},{'type':'ineq','fun':con,'jac':cj}],options={'maxiter':220 if dense else 115,'ftol':4e-12})
   if min(con(res.x))>-4e-8 and abs(res.x@res.x-1)<1e-7:
    # Constraints are actually rechecked densely; no sign cert from this.
    c=P@res.x; dy=np.linspace(0,y,4901); rb=np.r_[0,np.geomspace(.0001,10000,2201)]
    rr=tensor(l*(1-dy),l*dy,W)[0]; launch=np.concatenate(radial_launch(rb,W))
    mv=lambda T:float(min(np.einsum('i,kij,j->k',c,T,c)))
    zz.append({'value':float(res.fun),'c':c.tolist(),'min_dense_rho':mv(rr),'min_dense_launch':mv(launch),'min_scaled':float(min(con(res.x))),'status':res.message})
  if zz:out['rank1']=min(zz,key=lambda z:z['value'])
 return out
if __name__=='__main__':
 import warnings
 warnings.filterwarnings('ignore')
 W=np.array(W0)
 r=tensor(2.,1.1,W); Q=beam(3.1,1.1/3.1,W)
 print('stress identity',np.max(abs(Q-r[0]-r[1]+2*r[3])),flush=True)
 C=np.array(C0); print('CP255 replay', C@integral(21.64,22/45,W)@C,flush=True)
 grid=[(21.64,22/45),(3.,.4),(11.,.4),(16.,.485),(24.9,.49),(37.8,.488),(21.64,.53),(21.64,.9),(21.64,.99),(21.64,.98),(10.,.75),(3.,.75),(6.,.66),(4.,.75),(18.,.6),(40.,.65)]
 cases=[(a,b,c,None,W) for a,b in grid for c in ['L','D','LD']]
 cases += [(a,b,'LD',c,W) for a,b in grid[:10] for c in [1.,2.5]]
 cases += [(21.64,22/45,'LD',None,np.array(d)) for d in [[.6,1,2.3,5,8],[.6,.8,1,1.5,2.3,3.5,5,8,11]]]
 rs=[]
 for j,(l,y,mode,cap,w) in enumerate(cases):
  out=test(l,y,w,mode,cap);rs.append(out)
  k=out.get('rank1')
  print(j,l,y,mode,cap,out.get('value'),out.get('rounded_dual_margin'),None if not k else (k['value'],k['min_dense_rho'],k['min_dense_launch']),flush=True)
  json.dump(rs,open('screen.json','w'),indent=2)
