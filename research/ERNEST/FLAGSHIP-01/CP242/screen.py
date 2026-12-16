import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'baseline'))
from reconstruct import make
from cp236 import block,basis,derv,bq,comp,setup,spec,G
from optimize import positive_fixed,M
from compact_test import compact
from coupled import energy_audit
import numpy as np
from scipy.linalg import svd,eigh
from scipy.optimize import minimize
from numpy.polynomial.legendre import leggauss
E=19.5
def cols(s,g,k,L,U,V,w):
 A,B,Ap,Bp=basis(s,k,L,True)
 a=(A@U)*w;b=(B@V)*w;ap=(Ap@U)*w;bp=(Bp@V)*w
 R,Vrad=g.sol(s);m=R*(1-Vrad**2)/(2*G)
 def x(y,z):return (y[:,:,None]*z[:,None,:]+z[:,:,None]*y[:,None,:])/2
 n=2*(x(a,a)+x(b,b))
 Q=4*x(a,b)
 Bb=2*(-x(a,bp)+x(ap,b))
 rho=-2*Bb/R[:,None,None]**2+2*Q/R[:,None,None]**3
 return (4*np.pi/m)[:,None,None]*n,rho,Q,m
def args_at(center,half,g,k,L,U,V,w,order=80):
 x,y=leggauss(order)
 N,r,_,_=cols(center+half*x,g,k,L,U,V,w)
 return np.tensordot(y/2,N,axes=1),np.tensordot(y/2,r,axes=1)
def best(A):
 ev,v=eigh(A,subset_by_index=[len(A)-1,len(A)-1],check_finite=False)
 z=v[:,0];z=z*np.sign(z[np.argmax(abs(z))])
 return float(ev[0]),z
def dual(A,N,rho,neg=0):
 # Average norm + any positive density multiplier yields an upper bound under rho>=0.
 # Use cones from five selected points; also candidate average-norm minimax witness.
 groups=len(N)
 norm=np.linalg.norm(rho.reshape((groups,-1)),axis=1)
 N0=N-A[None]
 rr=rho/norm[:,None,None]
 def val(x):
  weights=x[:groups];v=x[groups:]
  C=A+np.tensordot(weights,N0,axes=1)+np.tensordot(v,rr,axes=1)
  y,z=best(C);grad=np.einsum('i,kij,j->k',z,np.r_[N0,rr],z)
  return y,grad
 x=np.zeros(2*groups)
 r=minimize(val,x,method='SLSQP',jac=True,bounds=[(0,1)]*groups+[(0,10)]*groups,constraints=[dict(type='ineq',fun=lambda x:1-x[:groups].sum(),jac=lambda x:-np.r_[np.ones(groups),np.zeros(groups)])],
            options={'maxiter':80,'ftol':2e-10})
 x=np.maximum(r.x,0)
 if x[:groups].sum()>1:x[:groups]/=x[:groups].sum()
 return val(x)[0],dict(w=x[:groups].tolist(),v=(x[groups:]/norm).tolist(),success=bool(r.success),avg_weight=float(1-x[:groups].sum()))
def check_frozen(c,g,k,L,s):
 R,u=g.sol(s);a,b,aa,bb=derv(k,L,c,s);B,Q=bq(a,b,aa,bb)
 rho=comp(R,B,Q)[:,0];mass=R*(1-u*u)/(2*G)
 n=2*(abs(a)**2+abs(b)**2)
 j=4*np.pi*n/mass; lam=4*np.pi*Q/mass
 return dict(max=float(j.max()),min=float(j.min()),mean=float(np.trapezoid(j,x=s)/(s[-1]-s[0])),minrho=float(rho.min()),minF=float((u*u).min()),minRprime=float(u.min()),phase_max=float(lam.max()),phase_min=float(lam.min()))
def cat(c,g,k,L,s0,radius):
 return check_frozen(c,g,k,L,s0+np.linspace(-radius,radius,1201))
def main():
 z,k,L,aux,meta=make()
 phase,p,geo,C,info=min((q for q in z if q[3]),key=lambda z:z[3][0]['F'])
 s0=C[0]['s'];sr,sw,A,B=aux
 U,e,Vh=svd(block(sr,sw,k,A,B,geo.sol(sr)[0]),full_matrices=False,check_finite=False)
 rows=[];seed={};viz=[]
 for fl in (0.,.35,.6):
  for h in (6,10,18,36):
   sel=(e>=fl)&(e<=h);u,v,Ue=U[:,sel],Vh.T[:,sel],e[sel]
   w=np.sqrt(E/(2*M*Ue))
   if len(w)==0:continue
   for radius in (.06,.12,.24):
    N,rho=args_at(s0,radius,geo,k,L,u,v,w,order=80)
    val,q=best(N)
    f=np.r_[u@(w*q),v@(w*q)]
    d=cat(f,geo,k,L,s0,radius)
    assert abs(val-d['mean'])<2e-6
    assert abs(M*np.dot(Ue,2*(w*q)**2)-E)<1e-12
    bnd=val;weights=None
    if (fl,h,radius) in [(0.,10,.24),(0.,18,.24),(0.,36,.24),(.6,10,.24),(.6,18,.24),(.6,36,.24),(0.,36,.12),(0.,36,.06)]:
     ss=s0+radius*np.array([-1,-.5,0,.5,1]);P,D,*_=cols(ss,geo,k,L,u,v,w)
     bnd,weights=dual(N,P,D)
     assert bnd<=val+1e-7
    check=None
    if (fl,h,radius) in [(0.,10,.24),(0.,36,.24),(.6,36,.24)]:
     NN,_=args_at(s0,radius,geo,k,L,u,v,w,order=160)
     check=best(NN)[0]
    row=dict(floor=fl,cap=h,radius=radius,modes=len(w),exact_avg_upper=val,dual_necessary_upper=bnd,dual=weights,reference_peak=e[sel].min(),independent_quadrature=check,eigen_candidate=d)
    rows.append(row); print('BOUND',fl,h,radius,round(val,7),round(bnd,7),round(d['minrho'],7),flush=True)
    if (fl,h,radius) in [(0.,10,.24),(0.,18,.24),(0.,36,.24),(.6,36,.24),(0.,36,.12)]:
     seed[(fl,h,radius)]=f
 Path('screen.json').write_text(json.dumps(rows,indent=2)+'\n')
 parent=dict(phase=phase,focus=C[0],energy=info['energy'],stats=cat(p,geo,k,L,s0,.24))
 checks=[]
 for key,f in seed.items():
  for mix,sign in [(0.04,1),(.04,-1),(.16,1),(.16,-1),(.50,1),(1.,1)]:
   z=np.sqrt(1-mix)*p+sign*np.sqrt(mix)*f
   ans,g,audit=positive_fixed(z,geo,k,L,aux,E)
   r=dict(model=key,power_fraction=mix,sign=sign,projection=audit)
   if ans is not None:
    ex=compact(ans,g,k,L)
    if ex:
     ss=ex[0]['s'];r.update(extrema=ex[0],displacement=ss-s0,new={str(d):cat(ans,g,k,L,ss,d) for d in (.06,.12,.24)},old=cat(ans,g,k,L,s0,.24))
   checks.append(r)
   print('RESOLVE',key,mix,sign,audit.get('turn'),r.get('displacement'),r.get('new',{}).get('0.24'),flush=True)
   Path('result.json').write_text(json.dumps(dict(parent=parent,checks=checks),indent=2)+'\n')
if __name__=='__main__':main()
