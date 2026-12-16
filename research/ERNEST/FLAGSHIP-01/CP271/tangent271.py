import json,sys
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.linalg import svd,eigh
from numpy.polynomial.legendre import leggauss,legvander
from phase import Shape
p=Path(__file__).resolve().parent
a=p/'cp268/cp267/parent/original241'
sys.path.insert(0,str(a))
from reconstruct import make
from cp236 import basis,block,quadrature
parts,k,L,*_=make()
ph,c,g,ex,_=min((u for u in parts if u[3]),key=lambda r:r[3][0]['F'])
center=ex[0]['s']
half=.158;t0=.026897038468222334
def base(x):
 z=center+x;A,B=basis(z,k,L);u,v=np.split(c,2);return A@u,1j*(B@v),g.sol(z)[0]
def shape(x):
 z=x/half;win=np.maximum(0,1-z*z)**4
 return win[:,None]*legvander(np.clip(z,-1,1),15)
def elems(x):
 u,v,R=base(x); a=(u-v)/np.sqrt(2);b=(u+v)/np.sqrt(2)
 P=abs(b)**2;Q=abs(a)**2;Z=a.conj()*b
 H=(P+Q)/(2*(P-Q));K=2*np.real(Z)/(R*(P-Q))
 return a,b,R,H,K,Z
# Compute compensated primitive on a dedicated grid so coarse basis quadrature
# cannot alias derivatives of high degree or its small transition region.
G=np.linspace(-half,half,18001)
A,C,R,h,kappa,Z=elems(G)
assert np.min(abs(h))>=.5 and np.min(abs(A)*abs(C))>1e-5
assert np.min(abs(abs(C)**2-abs(A)**2)/(abs(C)**2+abs(A)**2))>.046
Hprime=CubicSpline(G,h)(G,1)
D=shape(G);primitive=CubicSpline(G,cumulative_simpson((Hprime-kappa)[:,None]*D,x=G,axis=0,initial=0))
def field(x):
 u,v,R=base(x);a=(u-v)/np.sqrt(2);c=(u+v)/np.sqrt(2)
 d=shape(x);ph=primitive(np.clip(x,-half,half))
 use=abs(x)<half
 # Multiplication applied only on the supported interval; outside, phi is constant.
 if np.any(use):
  h=(abs(c[use])**2+abs(a[use])**2)/(2*(abs(c[use])**2-abs(a[use])**2))
  ph[use]-=h[:,None]*d[use]
 aa=1j*a[:,None]*(ph-d/2);cc=1j*c[:,None]*(ph+d/2)
 return (cc+aa)/np.sqrt(2),(cc-aa)/np.sqrt(2),u,v
# Independent centered finite-difference check on the first shape, via
# literal conjugate phase rotation using the analytic d' formula.
test=np.r_[np.linspace(-.3,-.17,31),np.linspace(-.155,.155,401),np.linspace(.17,.3,31)]
du,dv,u,v=field(test)
def literal(x,eps):
 yy=np.linspace(-half,half,21001)
 a,c,r,h,kk,z=elems(yy)
 ss=yy/half;b=(1-ss**2)**4;dp=-8*ss/half*(1-ss**2)**3
 dj=4*np.imag(z*np.expm1(1j*eps*b))
 rate=-h*eps*dp-dj/(2*r*(abs(c)**2-abs(a)**2))
 P=CubicSpline(yy,cumulative_simpson(rate,x=yy,initial=0))
 uf,vf,_=base(x);a=(uf-vf)/np.sqrt(2);c=(uf+vf)/np.sqrt(2)
 b=shape(x)[:,0];s=P(np.clip(x,-half,half))
 AA=a*np.exp(1j*(s-eps*b/2));CC=c*np.exp(1j*(s+eps*b/2))
 return (CC+AA)/np.sqrt(2),(CC-AA)/np.sqrt(2)
valid=[]
for eps in (.0002,.0001,.00005):
 A0,C0=literal(test,eps);A1,C1=literal(test,-eps)
 valid.append(float(max(np.max(abs((A0-A1)/(2*eps)-du[:,0])),np.max(abs((C0-C1)/(2*eps)-dv[:,0])))))
assert valid[-1]<2e-7,valid
lo=-2*t0;xx=np.linspace(lo,0.,6001);a,c0,rr,hh,kk,zz=elems(xx)
# Delta q=−8 Re(Z)*d/R^3, proxy −2 pi G ∫R Delta q dy.
qv=np.trapezoid(16*np.pi*.1*np.real(zz)[:,None]/rr[:,None]**2*shape(xx),x=xx,axis=0)
def gl(lo,hi,w0,q):
 n=max(1,int(np.ceil((hi-lo)/w0)));x,w=leggauss(q);dx=(hi-lo)/n
 return (lo+(np.arange(n)[:,None]+.5*(x[None,:]+1))*dx).ravel(),np.tile(w*dx/2,n)
def gram(u,v,w):
 return np.real(u.conj().T@(w[:,None]*u)+v.conj().T@(w[:,None]*v))
def sym(A):return (A+A.T)/2
def fitcut(cut,qorder):
 seg=[gl(0,center-half,.12,qorder),gl(center-half,center+half,.006,max(10,qorder)),gl(center+half,L,.12,qorder)]
 s=np.concatenate([x[0] for x in seg]);w=np.concatenate([x[1] for x in seg]);x=s-center
 du,dv,u,v=field(x);H=gram(du,dv,w)
 gu=1j*u;gv=1j*v;ge=float(w@(abs(u)**2+abs(v)**2))
 gamma=np.real((w*gu.conj())@du+(w*gv.conj())@dv)/ge
 du0=du-gu[:,None]*gamma;dv0=dv-gv[:,None]*gamma
 kk=np.arange(1,int(np.floor(L*cut/np.pi))+1)*np.pi/L
 U0,V0=basis(s,kk,L)
 b=block(s,w,kk,U0,V0,g.sol(s)[0]);P,energy,Wt=svd(b,full_matrices=False,check_finite=False)
 def coeff(u,v):
  c=P.T@(U0.T@(w[:,None]*u));d=Wt@(V0.T@(w[:,None]*(-1j*v)))
  return (c+d)/np.sqrt(2),(c-d)/np.sqrt(2)
 def quadratic(du,dv):
  plus,minus=coeff(du,dv);Hi=sym(gram(du,dv,w));neg=sym(np.real(minus.conj().T@minus))
  known=sym(np.real(plus.conj().T@plus+minus.conj().T@minus));return Hi,neg,sym(Hi-known)
 def diagnostics(Q):
  H,M,U=Q;B=[]
  for n in (4,8,12,16):
   sub=np.s_[:n,:n];h,m,u=H[sub],M[sub],U[sub]
   c=qv[:n];lh,O=eigh(h)
   assert lh[0]>0
   W=(O/(lh**.5))@O.T
   mm=sym(W@m@W);uu=sym(W@u@W);ds=W@c
   es,vs=eigh(mm)
   if es[0]<-1e-10:raise ValueError(es)
   ee,ev=eigh(mm+uu);ve=vs[:,0]
   rho=float(ve@uu@ve)
   f=lambda E,O:float(np.sqrt(np.sum((O.T@ds)**2/np.maximum(E,1e-15))))
   B.append(dict(dim=n,min_negative=float(es[0]),min_eigen_tail=rho,max_unresolved=float(eigh(uu,eigvals_only=True)[-1]),min_negative_plus_tail=float(ee[0]),max_proxy_per_norm=float(np.linalg.norm(ds)),max_proxy_per_negative=f(es,vs),max_proxy_per_neg_plus_tail=f(ee,ev),min_eig_mode_proxy=float(abs(ve@ds)),conditional_H=float(lh[-1]/lh[0])))
  return B
 zz=coeff(u[:,None],v[:,None])
 parentN=float(np.sum(abs(zz[1])**2)/(np.sum(abs(zz[0])**2)+np.sum(abs(zz[1])**2)))
 out=dict(cut=cut,q=qorder,n=len(kk),parent_negative=parentN,anchored=diagnostics(quadratic(du,dv)),gauge_removed=diagnostics(quadratic(du0,dv0)))
 print(cut,qorder,'n',len(kk),out['anchored'][-1],flush=True)
 return out
out=dict(center=center,support=[-half,half],cut_time=t0,min_AC=float(np.min(abs(A)*abs(C))),fd_errors=valid,results=[])
for K,q in ((44,8),(72,8),(100,8),(100,12)):
 out['results'].append(fitcut(K,q));(p/'result271.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
