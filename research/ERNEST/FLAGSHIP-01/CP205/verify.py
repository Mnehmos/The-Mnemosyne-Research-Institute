"""Exact Bessel data, trial energy-normalized quadrature matrices and limiting controls."""
import json
import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import spherical_jn, airy, betaincc, jv
from parent202 import T,r0,C,rule,matrix

def cut(x):
 # C^5 cutoff; a regularized beta survival function on the transition.
 t=np.clip((x-2)/2,0,1)
 return betaincc(6,6,t),-1386*t**5*(1-t)**5

def cell(k,t,p,eps,m,case="masked"):
 t=t[:,None];p=p[None,:];r=r0+eps*t;E=np.hypot(p,m);z=p*r;nu=k+.5
 def radial(l):
  root=np.sqrt(np.pi/(2*z))
  v=root*jv(l+.5,z)
  d=root*jv(l-.5,z)-(l+1)*v/z
  return p*v,eps*p*p*d
 A,D=radial(k-1);B,F=radial(k)
 c=np.sqrt(.5*(1+m/E)); d=p/np.sqrt(2*E*(E+m))
 V=C*(c*A-1j*eps*d*B)/np.sqrt(E)
 Vt=C*(c*D-1j*eps*d*F)/np.sqrt(E)
 if case=="masked":
  h,dh=cut((z-nu)/nu**(1/3))
  Vt=h*Vt+V*(dh*eps*p/nu**(1/3))
  V=h*V
 ph=np.exp(-1j*(E*t+p*r0))*1j**(k-1)
 return V*ph,(Vt-1j*E*V)*ph,E

def mats(k,eps,m,case,N,nt):
 nu=k+.5
 if case=="masked":
  p0=max(.1,(nu-13*nu**(1/3))/(r0+T))
  p1=(nu+4*nu**(1/3))/(r0-T)
 else:
  p1=(nu+2*nu**(1/3))/(r0+T)
  p0=max(.025,p1-8*nu**(1/3)/(r0+T))
 knots=np.linspace(p0,p1,12+1)
 p,wp=rule(N,0,1)
 x=(knots[:-1,None]+np.diff(knots)[:,None]*p).ravel()
 W=np.zeros((len(x),len(knots)-1));B=(4*p*(1-p))**5
 for i,h in enumerate(np.diff(knots)):
  W[i*N:(i+1)*N,i]=wp*h*B/np.sqrt(h*(wp@B**2))
 t,wt=rule(nt,-T,T);wt*=np.maximum(0,1-(t/T)**2)**6
 a,dt,E=cell(k,t,x,eps,m,case)
 S=matrix(a@W,dt@W,wt)
 A=(a*np.sqrt(E))@W
 Q=A.conj().T@(wt[:,None]*A)
 assert np.max(abs(S-S.conj().T))<1e-12
 return np.array([eigvalsh(S)[0],eigvalsh(Q)[0],np.linalg.norm(S-Q,2),eigvalsh(S)[-1]])

def mixed(k,eps,N,nt):
 nu=k+.5
 Q=1.35*nu/(r0-T)
 t,wt=rule(nt,-T,T);wt*=np.maximum(0,1-(t/T)**2)**6
 xc,wc=rule(N,0.,1.)
 def assemble(plo,phi,mode):
  edges=np.linspace(plo,phi,8)
  centers=(edges[:-1]+edges[1:])/2
  width=min(.5,(phi-plo)/7)
  px=(centers[:,None]+width*(xc-.5)).ravel()
  W=np.zeros((len(px),len(centers)));B=(4*xc*(1-xc))**5
  for i in range(len(centers)):
   W[i*N:(i+1)*N,i]=wc*width*B/np.sqrt(width*(wc@B**2))
  a,dt,_=cell(k,t,px,eps,1.,mode)
  return a@W,dt@W
 a,b=assemble(max(.1,(nu-12*nu**(1/3))/(r0+T)),(nu+4*nu**(1/3))/(r0-T),"masked")
 c,d=assemble(Q,2.5*Q,"unmodified")
 x=.5j*(a.conj().T@(wt[:,None]*d)-b.conj().T@(wt[:,None]*c))
 return float(np.linalg.norm(x,2))

def main():
 sy=[]
 for k in (32,64,256,1024,4096,16384):
  nu=k+.5
  x=np.linspace(-10,4,151);z=nu+nu**(1/3)*x
  u=z*spherical_jn(k,z); up=spherical_jn(k,z)+z*spherical_jn(k,z,derivative=True)
  a,ap,*_=airy(-2**(1/3)*x)
  v0=np.sqrt(np.pi/2)*2**(1/3)*a
  v1=-np.sqrt(np.pi/2)*2**(2/3)*ap
  rnd=(nu-3*nu**(1/3))*np.geomspace(.02,1,120)
  rr=rnd*spherical_jn(k,rnd)
  ss=spherical_jn(k,rnd)+rnd*spherical_jn(k,rnd,derivative=True)
  w=np.exp(-.7*(nu-rnd)/nu**(1/3))
  sy.append(dict(k=k,airy_amplitude_error=float(max(abs(u/nu**(1/6)-v0))),
           airy_derivative_error=float(max(abs(up*nu**(1/6)-v1))),
           evanescent_amplitude=float(max(abs(rr)/w/nu**(1/6))),
           evanescent_derivative=float(max(abs(ss)/w*nu**(1/6)))))
 cases=[]
 for k in (32,64,128,256,512):
  for eps in (-1,1):
   for m in (0.,1.):
    for mode in ("masked","unmodified"):
     nt=210+k//5
     a=mats(k,eps,m,mode,16,nt); b=mats(k,eps,m,mode,24,2*nt)
     delta=float(max(abs(a-b)))
     assert delta<2e-7,(k,eps,m,mode,delta)
     cases.append(dict(k=k,ray=eps,mass=m,case=mode,stress_floor=float(b[0]),positive_floor=float(b[1]),
          remainder_norm=float(b[2]),stress_top=float(b[3]),refinement=delta))
 import sys
 print("low matrices checked",len(cases),file=sys.stderr,flush=True)
 # Derivative check including nonzero cutoff derivative, on test points near turning.
 der=[]
 for k in (32,128,1024):
  for eps in (-1,1):
   p=(k+.5+(k+.5)**(1/3)*np.array([-4.,0.,2.75,3.5]))/r0
   t=np.array([-.003,.004]);h=5e-8
   A,D,_=cell(k,t,p,eps,1.)
   fd=(cell(k,t+h,p,eps,1.)[0]-cell(k,t-h,p,eps,1.)[0])/(2*h)
   err=float(np.max(abs(fd-D))/np.max(abs(D)))
   assert err<5e-7
   der.append(err)
 cross=[]
 for k in (64,128,256,512):
  for eps in (-1,1):
   nt=210+k//2
   a=mixed(k,eps,16,nt);b=mixed(k,eps,24,2*nt)
   print("mixed",k,eps,a,b,file=sys.stderr,flush=True)
   cross.append(dict(k=k,ray=eps,coupling=b,refinement=abs(a-b)))
   assert abs(a-b)<5e-8,(k,eps,a,b)
 # Audit the cylindrical implementation with SciPy's dedicated spherical routines.
 overlap=[]
 for k in (32,128,512,1024):
  z=np.linspace(max(.35*(k+.5),(k+.5)-12*(k+.5)**(1/3)),(k+.5)+60*(k+.5)**(1/3),91)
  for l in (k-1,k):
   root=np.sqrt(np.pi/(2*z)); a=root*jv(l+.5,z)
   b=root*jv(l-.5,z)-(l+1)*a/z
   d=float(max(np.max(abs(a-spherical_jn(l,z))),np.max(abs(b-spherical_jn(l,z,derivative=True)))))
   assert d<5e-13
   overlap.append(d)
 print(json.dumps(dict(symbol_trials=sy,matrices=cases,mixed=cross,cutoff_derivative_checks=der,cylindrical_spherical_overlap=overlap),indent=2))
if __name__=="__main__":main()
