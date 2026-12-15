"""Exact finite-boundary 1st-order scattering and independent gate bilinears."""
import json,numpy as np
from scipy.integrate import solve_ivp,simpson
from scipy.special import wrightomega
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
O=1/np.sqrt(27.);XR=1.4
def geo(x,k):
 a=wrightomega(.5*x-1.);r=2*(1+a);f=a/(1+a)
 return r,f,k*np.sqrt(f)/r
def act(x,k):
 a=wrightomega(.5*x-1.)
 # 2 asinh(sqrt(a)) equals 2 artanh(sqrt(f)) without loss far out.
 return 2*k*np.arcsinh(np.sqrt(a))
def rhs(x,z,E,k):
 _,_,v=geo(x,k);a,b=z
 return 1j*np.array([E*a-v*b,v*a-E*b])
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def modes(E,k,X,ref):
 L=-143.-8*ref
 hu=np.array([0.,np.exp(-1j*E*L)])
 l=solve_ivp(lambda x,z:rhs(x,z,E,k),(L,max(X.max(),XR)),hu,method='DOP853',rtol=2e-11/(1+ref*50),atol=3e-13/(1+ref*50),max_step=1.,dense_output=True)
 # Deep positive band here; normalize every step while integrating from far exterior.
 turn=brentq(lambda x:geo(x,k)[2]-E,3.-2*np.log(2.),5*k/E,xtol=1e-9)
 R=(48+29*ref)*turn+10
 r,f,v=geo(R,k); vp=v*(3-r)/r**2
 p=np.sqrt((E+v)*(E-v));t=.5*np.arctanh(v/E);b=1j*E*vp/(4*p**3)
 init=np.array([np.cosh(t)+np.sinh(t)*b,np.sinh(t)+np.cosh(t)*b])
 init/=np.sqrt(abs(init[0])**2-abs(init[1])**2)
 x=R;hlog=0.;norm=np.linalg.norm(init);z=init/norm;hlog+=np.log(norm)
 order=np.argsort(-X); find=0; out=np.empty((2,len(X)),complex);la=np.zeros(len(X))
 while x>min(X.min(),XR)+1e-13:
  # On this monotone half, bound WKB-free integration step by local speed
  # and cap maximum relative change in large radius.
  d=min(.19*(3+abs(x)), 7./(E+geo(x,k)[2]))
  nx=max(min(X.min(),XR),x-d)
  if x>XR and nx<XR:nx=XR
  q=solve_ivp(lambda y,z:rhs(y,z,E,k),(x,nx),z,method='DOP853',
    rtol=2e-11/(1+ref*50),atol=3e-13/(1+ref*50),dense_output=True)
  assert q.success
  while find<len(X) and X[order[find]]>=nx-1e-12:
   j=order[find];out[:,j]=q.sol(X[j]);la[j]=hlog;find+=1
  z=q.y[:,-1];m=np.linalg.norm(z);z=z/m;hlog+=np.log(m);x=nx
  if x==XR:Rm=z.copy();im=hlog
 assert find==len(X) and l.success
 Lm=l.sol(XR);W=det(Lm,Rm)
 # Psi horizon incident is -(unit outgoing right)/W(un-normalized);
 # right seed's arbitrary phase and huge overall scale cancel.
 U=-out*np.exp(la-im)[None,:]/W
 RL=det(Rm,np.conj(Lm[::-1]))/W
 logtp=-2*(np.log(abs(W))+im)
 flux=abs(1-abs(RL)**2-np.exp(logtp))
 u0=np.array([1,-1j])[:,None]*np.exp(-act(X,k))
 dg=np.max(np.abs(U-u0))/np.max(np.abs(u0))
 G=l.sol(X)
 # Right incidence is T times the left outgoing solution.
 logA=logtp*.5+np.log(np.max(abs(G),axis=1))
 Gp=np.transpose(np.array([rhs(x,z,E,k) for x,z in zip(X,G.T)]))
 logD=logtp*.5+np.log(np.max(abs(Gp),axis=1))
 DL=np.transpose(np.array([rhs(x,z,E,k) for x,z in zip(X,U.T)]))
 return dict(E=E,physical_flux=float(flux),log10T2=float(logtp/np.log(10)),log_right=logA.tolist(),
   log_right_dx=logD.tolist(),log_left=np.log(np.max(abs(U),axis=1)).tolist(),log_left_dx=np.log(np.max(abs(DL),axis=1)).tolist(),
   reflection_error=float(abs(RL+1j)),left_static_rel=float(dg))
