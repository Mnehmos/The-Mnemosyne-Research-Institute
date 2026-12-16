"""CP237: finite positive-frequency optimization of a signed ray integral."""
import numpy as np,json
from pathlib import Path
from scipy.linalg import eigh,svd
from scipy.integrate import simpson,cumulative_simpson
from scipy.signal.windows import tukey
from cp236 import setup,spec,block,bg,basis,bq,derv,comp,turning_for,G
from prior_selfsolve import fixed,evolved
from prior233 import source
from scipy.ndimage import maximum_filter1d
M=16*np.pi
H=lambda X:(X+X.conj().swapaxes(-1,-2))/2
def matrices(s,k,L,geo,U,V,e,t,side):
 # Relative coordinate s is initial proper distance, ds/dt=side in frozen lapse-one metric.
 r=geo.sol(s)[0]
 A,B,dA,dB=basis(s,k,L,True)
 a=A@U/np.sqrt(2); b=1j*B@V/np.sqrt(2)
 da=dA@U/np.sqrt(2); db=1j*dB@V/np.sqrt(2)
 def chir(sign):
  p=np.exp(-1j*sign*t[:,None]*e)
  u=a*p; v=b*p; q=da*p; z=db*p
  outer=lambda x,y:x.conj()[:,:,None]*y[:,None,:]
  A0=H(1j*(outer(u,q)+outer(v,z))); B0=H(1j*(outer(u,z)+outer(v,q)))
  Q0=H(1j*(outer(v,u)-outer(u,v)))
  return ((-4*B0+side*sign*4*A0)/r[:,None,None]**2+2*Q0/r[:,None,None]**3)
 return H(chir(1)+chir(-1)),r
def exact_src(t,s,k,L,geo,U,V,e,q,side):
 r=geo.sol(s)[0]
 A,B,dA,dB=basis(s,k,L,True)
 phases=np.exp(-1j*t[:,None]*e)
 p=phases*q
 right=(np.einsum('ij,ij->i', A@U,p),np.einsum('ij,ij->i', 1j*B@V,p))
 d_right=(np.einsum('ij,ij->i', dA@U,p),np.einsum('ij,ij->i', 1j*dB@V,p))
 p=phases.conj()*q
 left=np.array((np.einsum('ij,ij->i', A@U,p),np.einsum('ij,ij->i', 1j*B@V,p))).conj()
 d_left=np.array((np.einsum('ij,ij->i', dA@U,p),np.einsum('ij,ij->i', 1j*dB@V,p))).conj()
 X=np.zeros((8,len(s)),complex);D=np.zeros_like(X);X[0]=r;X[4:6]=right;X[6:]=left;D[4:6]=d_right;D[6:]=d_left
 _,rho,pr,pt,f,_,_=source(X,D,0)
 return (rho+pr+2*side*f)/2
 # U,V shapes have not included 1/sqrt(2) in this independent function.
def mat_int(t,E,window):
 return simpson(E*window[:,None,None],x=t,axis=0)
def constraint(c,k,L):
 x=np.linspace(1e-4,L,int(np.ceil(L/.013))+1)
 b,q=bq(*derv(k,L,c,x))
 return turning_for(L,x,b,q,1.)
def projection(L,k,aux,geo,c):
 s,w,A,B=aux
 C=block(s,w,k,A,B,geo.sol(s)[0])
 return spec(C,c)
def positive_fixed(c0,geo,k,L,aux,power,maxit=20):
 # Fixed profile projection on updated geometry, energy target (not old mass).
 ref=c0.copy()
 c=c0.copy(); audits=[]
 for j in range(maxit):
  p,st=projection(L,k,aux,geo,ref)
  cnext=p*np.sqrt(power/(M*st['positive_energy']))
  err=np.linalg.norm(cnext-c)/np.linalg.norm(cnext)
  geo,inf=constraint(cnext,k,L)
  audits.append([float(err),inf['min_F']])
  if inf['turn']:
   return None,geo,dict(turn=True,stage=j,info=inf,audits=audits)
  _,audit=projection(L,k,aux,geo,cnext)
  neg=audit['negative_fraction']
  c=cnext
  if err<3e-8 and neg<1e-13:
   return c,geo,dict(turn=False,converged=True,info=inf,audits=audits,energy=M*audit['signed_energy'],norm=float(np.vdot(c,c).real),negative=neg)
 return None,geo,dict(turn=False,converged=False,audits=audits,info=inf)
def base_env(L=36,kmax=36,alpha=.475):
 c,geo,k,aux,ref=fixed(L,kmax,alpha)
 assert c is not None and ref['converged']
 rod=np.linspace(1e-4,L,8001)
 center=rod[np.argmin(geo.sol(rod)[1]**2)]
 return c,geo,k,aux,ref,center
def calc(L,kmax,full=True):
 c,geo,k,aux,ref,center=base_env(L,kmax)
 s,w,A,B=aux
 C=block(s,w,k,A,B,geo.sol(s)[0]);U,E,Vh=svd(C,full_matrices=False,check_finite=False)
 U=U[:,::-1]; E=E[::-1]; V=Vh.T[:,::-1]
 ctr=float(center); r0,v0=geo.sol(ctr)
 print('control',L,kmax,ctr,r0,v0,ref['total_energy'],flush=True)
 rows=[]; pick={}; directmax=0.
 for band in [(.6,3),(1.5,6),(3,10),(.6,6),(.6,10)]:
  keep=(E>=band[0])&(E<=band[1]);u,e,v=U[:,keep],E[keep],V[:,keep]
  Z=np.r_[u,v]/np.sqrt(2)
  t=np.linspace(0,.52,521)
  Q,r=matrices(ctr-t,k,L,geo,u,v,e,t,-1)
  S=-4*np.pi*G*r[:,None,None]*Q
  q0=Z.T@c
  out0=np.einsum('i,tij,j->t',q0.conj(),S,q0).real
  test=np.random.default_rng(370+int(band[0]*10)).normal(size=(2,len(e)))
  q=test[0]+1j*test[1]
  q=q/np.linalg.norm(q)
  want=exact_src(t,ctr-t,k,L,geo,u,v,e,q,-1)
  pred=np.einsum('i,tij,j->t',q.conj(),Q,q).real
  diff=float(max(abs(pred-want)))
  directmax=max(diff,directmax);assert diff<5e-10
  # Global norm and energy limits are independent of local positive stress.
  # Norm localization is measured, not imposed; no claim of a localized optimizer.
  F0=Z.T@c
  xloc=np.linspace(.55,3.65,651); X,Y=basis(xloc,k,L)
  loc=mat_int(xloc,(X@u)[:,:,None]*(X@u)[:,None,:]+(Y@v)[:,:,None]*(Y@v)[:,None,:],np.ones(len(xloc)))/2
  for end,label in [(.10,'prefix'),(.20,'prefix'),(.35,'prefix'),(.52,'prefix'),(.35,'taper'),(.52,'taper')]:
   ix=int(round(end/.001))+1;tt=t[:ix]
   Qend=mat_int(tt,S[:ix],np.ones(ix) if label=='prefix' else tukey(ix,.4))
   W=np.sqrt(M*e);Qend=H(Qend/W[:,None]/W)
   ev,vec=eigh(Qend,subset_by_index=[len(e)-2,len(e)-1])
   q=vec[:,-1]/W
   state=Z@q
   norms=float(np.vdot(q,q).real)
   frac=float(np.vdot(q,loc@q).real/norms)
   curve=cumulative_simpson(np.einsum('i,tij,j->t',q.conj(),S,q).real,x=t,initial=0)
   use=float(curve[ix-1]);max_prefix=float(curve.max())
   row=dict(band=band,n=len(e),end=end,kind=label,lambda_max=float(ev[-1]),eig_gap=float(ev[-1]-ev[-2]),
            direct_err=diff,prefix_at_end_per_E=use,best_prefix_per_E=max_prefix,local_fraction=frac,norm_per_E=norms,
            best_prefix_t=float(t[np.argmax(curve)]),minimum_energy_frozen_to_reverse=float(v0/max_prefix) if max_prefix>0 else None,
            band_projected_parent_prefix=float(simpson(out0[:ix],x=tt)))
   rows.append(row)
   if label=='prefix':pick[band,end]=(state,row)
   print('PILOT',row,flush=True)
 data=dict(L=L,kmax=kmax,center=ctr,R=float(r0),V=float(v0),prior=ref,rows=rows,identity_error=directmax)
 return data,pick,(c,geo,k,aux)
if __name__=='__main__':
 a,p,_=calc(36,36)
 Path('frozen.json').write_text(json.dumps(a,indent=1)+'\n')
 np.savez('witnesses.npz',**{f'{x[0]}_{x[1]}_{t}':v[0] for (x,t),v in p.items()})
