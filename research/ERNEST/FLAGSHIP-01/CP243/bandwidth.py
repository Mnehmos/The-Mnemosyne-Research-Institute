import numpy as np,json
from pathlib import Path
from scipy.linalg import svd
from scipy.optimize import minimize_scalar
from method import make,geom,chart_data,G,M,block,basis,bq,comp
def split(p):
 return np.split(p,2)
def meanv(x,e):
 q=abs(x)**2;q/=q.sum();m=float(q@e)
 return m,float(q@(e-m)**2)
def check(p,g,k,L,aux,center,seed_bank):
 s,weights,A,B=aux
 U,e,Vh=svd(block(s,weights,k,A,B,g.sol(s)[0]),full_matrices=False,check_finite=False)
 V=Vh.T
 Ap=np.sqrt(2/L)*np.cos(s[:,None]*k)*k
 ob=__import__('scipy').special.spherical_jn
 X=s[:,None]*k;Bp=np.sqrt(2/L)*(ob(1,X)+X*ob(1,X,derivative=True))*k
 R=g.sol(s)[0]; gap0=1/(2*float(g.sol(center-.24)[0]))
 def cases(z,x):
  a,b=split(z)
  aa=A@a;bb=B@b
  qa=Bp@b+bb/R; qb=-Ap@a+aa/R
  ex=A@(U@(e*x));ey=B@(V@(e*x))
  C=weights@(abs(aa)**2+abs(bb)**2)
  err=float(np.sqrt((weights@(abs(qa-ex)**2+abs(qb-ey)**2))/C))
  mean,var=meanv(x,e)
  eff=(np.sqrt(var)+err)**2
  band=lambda h,vr: vr/(vr+(mean-h)**2) if mean>h else 1.
  ratio=band(gap0,eff)
  mask=(s>center-.24)&(s<center+.24)
  rho0,pr0=comp(R,*bq(aa,1j*bb,Ap@a,1j*(Bp@b)))[:,:2].T
  rho=4/R**2*np.real(aa.conj()*qa+bb.conj()*qb)
  assert np.max(np.abs(rho[mask]-rho0[mask]))<1.e-9
  m=R*(1-g.sol(s)[1]**2)/(2*G)
  stats={}
  for name,sel in [('own',mask&(rho0+pr0<0)),('both_frozen_geometric',mask&(rho0+pr0<0)&(4*np.pi*4*np.real(aa.conj()*bb)>m))]:
   nut=float((weights[sel]@(abs(aa[sel])**2+abs(bb[sel])**2))/C)
   massnorm=float((weights[sel]@m[sel])/(8*np.pi*C)) if np.any(sel) else 0.
   assert nut<=ratio+2e-11,(nut,ratio)
   if name.startswith('both'):assert massnorm<=nut+2e-11
   stats[name]=dict(nodes=int(sel.sum()),fraction=nut,normalized_mass_cost=massnorm)
  return dict(omega=mean,var=var,operator_defect=err,variance_cap=ratio,mean_energy=M*2*np.dot(e,abs(x)**2),total_n=2*C,projection_rel_norm=float(np.linalg.norm(z-np.r_[U@x,V@x])/np.linalg.norm(z)),windows=stats)
 out={}
 for label,z in [('prior',p)]+[(k,seed_bank[k]) for k in seed_bank.files if 'matched_eigen' in k or 'direct' in k]:
  a,b=split(z);x=(U.T@a+V.T@b)/2
  out[label]=cases(z,x)
 for omega in [.25,.6,1.,2.,4.,8.,12.]:
  ii=int(np.argmin(abs(e-omega)));x=np.zeros(len(e));x[ii]=np.sqrt(19.5/(2*M*e[ii]))
  z=np.r_[U@x,V@x];out[f'single_{omega}']=cases(z,x)
 rg=np.random.default_rng(243)
 for omega in [.8,1.6,3.2,6.4]:
  ok=abs(e-omega)<.20
  if ok.sum()<2:continue
  for j in range(4):
   x=(rg.standard_normal(len(e))+1j*rg.standard_normal(len(e)))*ok
   x*=np.sqrt(19.5/(2*M*np.dot(e,abs(x)**2)))
   out[f'band_{omega}_{j}']=cases(np.r_[U@x,V@x],x)
 for key,z in out.items():print(key,z['omega'],z['var'],z['operator_defect'],z['variance_cap'],z['windows'],flush=True)
 return dict(h=gap0,data=out)
if __name__=='__main__':
 xs,k,L,aux,meta=make()
 _,p,g,C,_=min((a for a in xs if a[3]),key=lambda a:a[3][0]['F'])
 r=check(p,g,k,L,aux,C[0]['s'],np.load('seed_bank.npz'))
 Path('bandwidth.json').write_text(json.dumps(r,indent=2)+'\n')
