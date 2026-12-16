import os,sys,json
from pathlib import Path
import numpy as np
from scipy.linalg import svd,eigh
from scipy.optimize import minimize
from scipy.integrate import simpson
from numpy.polynomial.legendre import leggauss
P=Path(__file__).resolve().parent
sys.path[:0]=[str(P/'cp242'),str(P/'cp242'/'baseline')]
from screen import cols,best
from reconstruct import make
from cp236 import block,basis,derv,bq,comp,setup,G
from optimize import positive_fixed,M
from compact_test import compact
E0=19.5
def geom(z,geo,k,L,s):
 r,u=geo.sol(s)
 b,q=bq(*derv(k,L,z,s))
 c=(1-u*u)/r
 rhot=comp(r,b,q)[:,0]
 rx2=c/2-4*np.pi*G*r*rhot
 m=r*(1-u*u)/(2*G)
 return r,u,c,rhot,rx2,m
def quad(center,w,n):
 z,y=leggauss(n)
 return center+w*z/2,y/2
def op(p,geo,k,L,u,v,w,s):
 r,Rx,C,rho,g,m=geom(p,geo,k,L,s)
 N,D,Q,_=cols(s,geo,k,L,u,v,w)
 norm=4*np.pi/m
 A=Q*norm[:,None,None]
 t=1-2*g/C
 target=np.maximum(1,t)
 density=(8*np.pi*G*r/C)[:,None,None]*D
 # Both equivalent forms independently retained for diagnostics.
 assert np.max(abs(target - (1+2*np.maximum(-g,0)/C)))<1e-13
 assert np.max(abs(t - rho*(8*np.pi*G*r/C)))<1e-13
 return A,target,density,t,N,m
def dual(A,K,D,B,d,tau):
 # Weighted normalized cross/own margin <= average/sampled convex combination.
 # Signed density residual |q*Dq-d|<=tau; subtract mu*d and add tau|mu|.
 n=len(B); m=len(d); X=K-A[None,:,:]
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
 S=x[:n]@B-mus@d+tau*float(np.sum(np.abs(mus)))
 l,v=eigh(K0,check_finite=False)
 q=v[:,-1];ub=float(l[-1]+S)
 assert ub<=capped+1.e-9,(ub,capped)
 # Verify spectrum by reconstructing all eigenvalues; the residual controls
 # the stored floating matrix, not Galerkin/truncation or geometry errors.
 approx=(v*l)@v.T
 err=float(np.linalg.norm(K0-approx,ord='fro')+np.linalg.norm(v.T@v-np.eye(len(v)),ord='fro')*max(1,max(abs(l))))
 assert err<2.e-8
 return ub+err,q,dict(multipliers=mus.tolist(),node_weights=x[:n].tolist(),mean_weight=float(1-x[:n].sum()),tau=tau,fit_ok=bool(res.success),iters=int(res.nit),
                           eigen_error=err)
def no_match(A,K,B):
 n=len(B); D=np.empty((0,len(A),len(A)))
 return dual(A,K,D,B,np.array([]),0)
def state(c,geo,k,L,s):
 r,u=geo.sol(s)
 y,q=bq(*derv(k,L,c,s))
 rho,pr=comp(r,y,q)[:,:2].T
 curvature=.5*(1-u*u)/r-4*np.pi*G*r*rho
 cros=8*np.pi*G*q/r**2-(1-u*u)/r
 ownA=cros+2*curvature
 ownB=-4*np.pi*G*r*(rho+pr)
 assert max(abs(ownA-ownB))<1e-10
 worse=np.minimum(cros,ownA)
 return dict(cross_min=float(cros.min()),own_min=float(ownA.min()),weak_min=float(worse.min()),weak_best=float(worse.max()),
             weak_mean=float(simpson(worse,x=s)/(s[-1]-s[0])),min_rho=float(rho.min()),min_F=float(np.min(u*u)),max_F=float(np.max(u*u)),
             min_Rprime=float(u.min()),local_positive=int(sum(worse>0)),width=float(s[-1]-s[0]),center=float((s[-1]+s[0])/2))
def chart_data(c,geo,k,L,s):
 r,u=geo.sol(s);b,q=bq(*derv(k,L,c,s));rho,pr=comp(r,b,q)[:,:2].T
 a=8*np.pi*G*q/r**2-(1-u*u)/r
 o=-4*np.pi*G*r*(rho+pr)
 return np.c_[s,r,u,rho,pr,q,a,o]
def check_metric_derivative(c,geo,k,L,s):
 # Test with the exact earlier RHS source, not its Q rewrite.
 from prior233 import source,rhs
 cols=chart_data(c,geo,k,L,s)
 # Main independent check is against the derivative of R' itself in the
 # ODE dense output, plus chronological finite-grid source direct check.
 err=[]
 expected=(1-cols[:,2]**2)/(2*cols[:,1])-4*np.pi*G*cols[:,1]*cols[:,3]
 for eps in (.002,.001,.0005):
  got=(geo.sol(s+eps)[1]-geo.sol(s-eps)[1])/(2*eps)
  err.append(float(np.max(abs(got-expected))))
 return err
def optimize_main():
 cases,k,L,aux,meta=make()
 phase,p,g,C,info=min((r for r in cases if r[3]),key=lambda a:a[3][0]['F'])
 center=C[0]['s'];S,sw,A0,B0=aux
 U,e,Vh=svd(block(S,sw,k,A0,B0,g.sol(S)[0]),full_matrices=False,check_finite=False)
 rows=[];seeds=[];qt={}
 for width in (.12,.24,.48):
  for cap in (6,12,24,36):
   keep=(e>0)&(e<=cap);u,v=U[:,keep],Vh.T[:,keep];w=np.sqrt(E0/(2*M*e[keep]))
   x,y=quad(center,width,72)
   K,c,D,den,N,m=op(p,g,k,L,u,v,w,x)
   x2,y2=quad(center,width,144)
   K2,c2,D2,den2,N2,m2=op(p,g,k,L,u,v,w,x2)
   # Penalty integrand has a kink at the zero of R'', use independent
   # quadrature and also explicitly retain point-sampled tests.
   avg=np.einsum('k,kij->ij',y,K,optimize=True)
   av2=np.einsum('k,kij->ij',y2,K2,optimize=True)
   penalty=float(y2@c2)
   avg=av2-penalty*np.eye(len(w))
   xp=center+np.linspace(-width/2,width/2,11)
   H,b,Ds,d,*_=op(p,g,k,L,u,v,w,xp)
   direct,qd=best(avg)
   ub0,q0,r0=no_match(avg,H,penalty*0-b)
   ub5,q5,r5=dual(avg,H,Ds,-b,d,.05)
   ubE,qE,rE=dual(avg,H,Ds,-b,d,0)
   J=np.einsum('k,kij->ij',y2,(K2+N2)/2,optimize=True)
   lam=best(J)[0];minmass=float(np.min(geom(p,g,k,L,np.linspace(center-width/2,center+width/2,1601))[-1]))
   tail=E0/(2*cap*width*minmass)
   tails=dict(positive_channel_low=lam,tail=tail,combined=lam+tail-penalty)
   zparent=(u.T@p[:len(k)]+v.T@p[len(k):])/(2*w)
   W1=np.r_[u,v]*w[None]
   seedrows=[]
   for source,q in [('direct',qd),('unmatched',q0),('matched_eigen',qE)]:
    seedrows.append(dict(name=source,stage=state(W1@q,g,k,L,np.linspace(xp[0],xp[-1],961)),
                         density_11_error=float(np.max(abs(np.einsum('i,kij,j->k',q,Ds,q,optimize=True)-d))),
                         alignment=float(abs(np.vdot(zparent,q)))))
    if (width,cap) in [(0.12,12),(.12,24),(.24,24),(.48,24)]:
     seeds.append((width,cap,source,W1@q))
   row=dict(width=width,cap=cap,modes=len(w),min_omega=float(e[keep].min()),min_mass=minmass,actual_mean_penalty=penalty,independent_quad_penalty_diff=abs(float(y@c)-penalty),
            op_quad_fro_diff=float(np.linalg.norm(av2-np.einsum('k,kij->ij',y,K,optimize=True),ord='fro')),
            no_conditions=direct,minimax_unmatched=ub0,minimax_match5=ub5,minimax_match0=ubE,
            certificate_no_match=r0,certificate_tolerance=r5,certificate_exact=rE,tail_check=tails,seed_checks=seedrows)
   rows.append(row)
   print('FROZEN',width,cap,len(w),'pen',round(penalty,7),'direct',round(direct,7),'dual',*[round(n,7) for n in [ub0,ub5,ubE]],'tail',round(tails['combined'],7),flush=True)
   Path('frozen.json').write_text(json.dumps(dict(parent=C[0],energy=info['energy'],phase=phase,rows=rows),indent=2)+'\n')
 np.savez_compressed('seed_bank.npz',p=p,center=center,**{f'{a}-{b}-{x}':z for a,b,x,z in seeds})
 return seeds
if __name__=='__main__':optimize_main()
