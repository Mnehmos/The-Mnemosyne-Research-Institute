from pathlib import Path
import sys,json,itertools
sys.path.insert(0,str(Path(__file__).resolve().parent/'cp243'))
from method import make,quad,op,state,best,geom,block,E0,M
import numpy as np
from scipy.linalg import svd
from scipy.optimize import linprog
P=Path(__file__).resolve().parent
def dual(A,K,D,B,d,tau):
 # Weighted normalized cross/own margin <= average/sampled convex combination.
 # Signed density residual |q*Dq-d|<=tau; subtract mu*d and add tau|mu|.
 n=len(B); m=len(d); X=K-A[None,:,:]
 from scipy.optimize import minimize
 from scipy.linalg import eigh
 C=np.concatenate([X,D,-D])
 const=np.r_[B,-d+tau,d+tau]
 def fun(z):
  H=A+np.einsum('k,kij->ij',z,C,optimize=True)
  l,q=best(H)
  return l+z@const,np.einsum('i,kij,j->k',q,C,q,optimize=True)+const
 def constrain(z):return 1-z[:n].sum()
 def jac(z):return np.r_[-np.ones(n),np.zeros(2*m)]
 z=np.zeros(n+2*m)
 res=minimize(fun,z,method='SLSQP',jac=True,bounds=[(0,1)]*n+[(0,10)]*(2*m),constraints=[dict(type='ineq',fun=constrain,jac=jac)],
  options=dict(ftol=2e-10,maxiter=70))
 x=np.clip(res.x,0,None)
 if x[:n].sum()>1:x[:n]/=x[:n].sum()
 capped=fun(x)[0]
 # Independent reconstruction by full spectrum on the unscaled weight sum.
 mus=x[n:n+m]-x[n+m:]
 K0=(1-x[:n].sum())*(A+np.eye(len(A))*0.)+np.einsum('k,kij->ij',x[:n],K,optimize=True)+np.einsum('k,kij->ij',mus,D,optimize=True)
 S=x[:n]@B-mus@d+float(np.broadcast_to(tau,mus.shape)@np.abs(mus))
 l,v=eigh(K0,check_finite=False)
 q=v[:,-1];ub=float(l[-1]+S)
 assert ub<=capped+1.e-9,(ub,capped)
 # Verify spectrum by reconstructing all eigenvalues; the residual controls
 # the stored floating matrix, not Galerkin/truncation or geometry errors.
 approx=(v*l)@v.T
 err=float(np.linalg.norm(K0-approx,ord='fro')+np.linalg.norm(v.T@v-np.eye(len(v)),ord='fro')*max(1,max(abs(l))))
 assert err<2.e-8
 return ub+err,q,dict(multipliers=mus.tolist(),node_weights=x[:n].tolist(),mean_weight=float(1-x[:n].sum()),tau=np.asarray(tau).tolist(),fit_ok=bool(res.success),iters=int(res.nit),
                           eigen_error=err)
def test():
 z,k,L,aux,meta=make()
 phase,c,geo,j,meta1=min((p for p in z if p[3]),key=lambda p:p[3][0]['F']);s0=j[0]['s']
 r=json.load(open(P/'cp243'/'resource.json')); mu=float(r['omega']);v=float(r['variance'])
 data=[];phases=[]
 x,w,A,B=aux
 U,e,Vh=svd(block(x,w,k,A,B,geo.sol(x)[0]),full_matrices=False,check_finite=False)
 bands=[('separated',[.18,.52],[2.80,5.50]),('intermediate_gap',[.18,.52],[1.25,5.50]),('high_only',[],[.60,7]),('broad',[],[.18,12])]
 for name,low,high in bands:
  ihi=(e>=high[0])&(e<=high[1]);ilo=((e>=low[0])&(e<=low[1])) if low else np.zeros_like(ihi)
  iz=ilo|ihi;fr=e[iz];lg=ilo[iz];hg=ihi[iz]
  u,vh=U[:,iz],Vh.T[:,iz];wn=np.sqrt(E0/(2*M*fr))
  mm=np.stack([np.ones(len(fr)),1/fr,fr])
  rhs=np.array([1.,1/mu,(v+mu*mu)/mu])
  opts=dict(method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
  wLP=linprog(-lg.astype(float),A_eq=mm,b_eq=rhs,bounds=(0,None),**opts)
  if not wLP.success:
   data.append(dict(family=name,infeasible=True,reason=wLP.message));continue
  lp2=linprog(lg.astype(float),A_eq=mm,b_eq=rhs,bounds=(0,None),**opts)
  assert lp2.success and np.max(abs(mm@wLP.x-rhs))<2e-10 and np.max(abs(mm@lp2.x-rhs))<2e-10
  d1=np.diag(mu/fr);d2=np.diag(fr/rhs[2]); Ts=np.stack([d1,d2])
  for width,offset in [(0.12,0.),(.12,-.12),(.12,.12),(.24,0),(.48,0)]:
   center=s0+offset;gg,ww=quad(center,width,120)
   a,pen,d,tar,*_=op(c,geo,k,L,u,vh,wn,gg)
   tt=center+np.linspace(-width/2,width/2,11)
   K,B,D,b,*_=op(c,geo,k,L,u,vh,wn,tt)
   A=np.einsum('k,kij->ij',ww,a,optimize=True)-float(ww@pen)*np.eye(len(fr))
   cp=min(1,max(0,float(np.trace(A)/len(fr))))
   blank=lambda M:M.copy()
   blockdiag=(lg[:,None]==lg[None,:])
   Dz=np.concatenate([D,Ts])
   target=np.r_[b,1.,1.]
   raw,q0=best(A)
   moment,_,m0=dual(A,K,Ts,-B,np.ones(2),1e-9)
   loose,_,m1=dual(A,K,Dz,-B,target,np.r_[[.05]*len(b),[1e-9,1e-9]])
   exact,qe,m2=dual(A,K,Dz,-B,target,np.r_[[0.]*len(b),[1e-9,1e-9]])
   inco=None
   if low:
    inco,qi,m3=dual(A*blockdiag,K*blockdiag,Dz*blockdiag,-B,target,np.r_[[0.]*len(b),[1e-9,1e-9]])
   row=dict(family=name,low=low,high=high,width=width,offset=offset,modes=len(fr),E=E0,mu=mu,v=v,lp_active=[float(z) for z in fr[wLP.x>1e-10]],
     low_band_energy_fraction_min=float(lg@lp2.x),low_band_energy_fraction_max=float(lg@wLP.x),
     mean_without_constraints=raw,uniform_moments_only=moment,uniform_matched_5pct=loose,uniform_exact_match=exact,uniform_moment_matched_dephased=inco,
     certificates=dict(moment=m0,loose=m1,exact=m2,dephased=m3 if low else None))
   data.append(row)
   print(name,width,offset,len(fr),'active',loose,exact,'dephased',inco,'moments only',moment,flush=True)
   if width==.12 and offset==0. and low:
    support=wLP.x>1e-10
    wx=wLP.x[support];f=fr[support];W1=np.r_[u,vh][:,support]*wn[support]
    Ac=A[np.ix_(support,support)]
    Dp=D[:,:, :][:,support][:,:,support]
    q0=wx.copy()
    lbd=float(np.diag(Ac)@wx)
    prod=[0,.5*np.pi,np.pi,1.5*np.pi]
    rows=[]
    for aa in itertools.product(prod,repeat=len(wx)-1):
     q=np.sqrt(wx)*np.exp(1j*np.r_[0.,aa])
     s=np.linspace(tt[0],tt[-1],1001)
     re=state(W1@q,geo,k,L,s)
     obs=np.real(np.einsum('i,kij,j->k',q.conj(),Dp,q,optimize=True))
     re.update(phase=list(aa),mean_normalized_margin=float(np.vdot(q,Ac@q).real),max_density_mismatch=float(max(abs(obs-b))),
         verify_moment=float(max(abs(mm[:,support]@abs(q)**2-rhs))))
     assert re['verify_moment']<1e-9
     rows.append(re)
    phases.append(dict(name=name,eigenfrequencies=f.tolist(),probabilities_energy=wx.tolist(),fully_dephased_moment_same_avg=lbd,phase_rows=rows))
  Path('bands.json').write_text(json.dumps(dict(rows=data,phase_witnesses=phases),indent=2)+'\n')
if __name__=='__main__':test()
