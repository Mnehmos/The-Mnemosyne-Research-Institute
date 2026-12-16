"""Periodic Galerkin continuation; solve retained coefficients, test true H out of sample."""
from pathlib import Path
import json
from collections import defaultdict
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import root
D=Path(__file__).resolve().parent
E=lambda p: np.hypot(1,p)
V=lambda p:np.array([1.,(1-1j*p)/E(p)])/np.sqrt(2)
G=E(1)
def cp(n,sign):
 p=1+sign*n
 return sign/((G+E(p))*np.vdot(V(1),V(p)))
alpha0=np.sqrt(-sum(abs(cp(1,i))**2*(E(1+i)-G) for i in [-1,1])/sum(abs(cp(2,i))**2*(E(1+2*i)-G) for i in [-1,1]))
sx=np.array([[0,1],[1,0]])
def model(K,a):
 p=np.arange(-K,K+1); n=len(p); H=np.zeros((2*n,2*n),complex)
 free=np.zeros((2*n,n),complex)
 for k,m in enumerate(p):
  H[2*k:2*k+2,2*k:2*k+2]=[[0,1+1j*m],[1-1j*m,0]]
  free[2*k:2*k+2,k]=V(m)
  if k+3<n:
   H[2*k:2*k+2,2*k+6:2*k+8]=a/2*sx
   H[2*k+6:2*k+8,2*k:2*k+2]=a/2*sx
 val,w=eigh(H); wp=w[:,val>0]
 assert len(val)-len(wp.T)==n and np.min(abs(val))>=1-abs(a)-1e-10
 phases=np.flatnonzero(np.repeat(p%3==1,2))
 es,ws=eigh(H[np.ix_(phases,phases)])
 j=np.argmin(abs(es-G)); base=np.zeros(n*2,complex);base[phases]=ws[:,j]
 g=float(es[j]);b0=np.vdot(free[:,K+1],base)
 base*=np.conj(b0)/abs(b0)
 assert np.linalg.norm(H@base-g*base)<1e-11
 q=wp@(wp.conj().T@free)
 q-=np.outer(base,np.conj(base)@q)
 return p,H,val,w,q,base,g
def pack(p,x):
 return np.exp(1j*x[:,None]*p)
def apply(P,c):
 return P@c.reshape(len(P.T),2)
def rho(w,h):
 return np.sum(w.conj()*h,axis=1).real
def solve(K,a,s):
 p,H,val,eig,q,base,Gt=model(K,a); ids=np.arange(K+2,2*K+1);m=len(ids)
 cels=q[:,ids];L=q[:,K]*cp(1,-1); B=q[:,K-1]*cp(2,-1)
 x=np.arange(512)*np.pi/256
 A=pack(p,x); rho0=rho(apply(A,base),apply(A,H@base))
 def build(z):
  alpha=z[-1]; t=(L+B*alpha+cels@(z[:m]+1j*z[m:-1]))
  size=s*s*np.vdot(t,t).real
  if size>=.90: raise ValueError('invalid trial norm')
  u=np.sqrt(1-size)*base+s*t
  return u,t
 def res(z):
  c,t=build(z)
  profile=rho(apply(A,c),apply(A,H@c))-rho0
  low=np.fft.fft(profile)[1:K]/(s*len(x))
  return np.r_[low.real,low.imag,np.vdot(t,H@t-Gt*t).real]
 u0=np.zeros(2*m+1)
 u0[0]=cp(1,1).real;u0[m]=cp(1,1).imag
 u0[1]=alpha0*cp(2,1).real;u0[m+1]=alpha0*cp(2,1).imag;u0[-1]=alpha0
 sol=root(res,u0,method='hybr',tol=1e-11,options={"maxfev":8000})
 re=float(max(abs(res(sol.x))))
 assert re<2e-10,(K,a,s,re,sol.message)
 c,t=build(sol.x)
 x2=(np.arange(4096)+.731)*np.pi/2048
 A2=pack(p,x2)
 def real_cont(c):
  u=apply(A2,c);dx=apply(A2,(np.repeat(1j*p,2)*c))
  gam=1+a*np.cos(3*x2)
  return u,np.column_stack((dx[:,1]+gam*u[:,1],-dx[:,0]+gam*u[:,0]))
 S,HC=real_cont(c);R,HR=real_cont(base)
 eq=abs(rho(S,HC)-rho(R,HR))
 N=rho(S,S);Nr=rho(R,R)
 PR=(rho(S,S[:,::-1])-rho(R,R[:,::-1]))
 h1=np.mean(PR*np.exp(-1j*x2))
 e_omitted=np.fft.fft(rho(apply(A,c),apply(A,H@c))-rho0)[K:2*K+1]/len(x)
 neg=np.linalg.norm(eig[:,val<0].conj().T@c)
 physical_edge=np.linalg.norm(HC-apply(A2,H@c),axis=1).max()
 return dict(cutoff=K,contrast=a,eps=s,energy=Gt,parent_profile_range=[float(min(rho0)),float(max(rho0))],alpha=float(sol.x[-1]),
  fit_residual=re,held_density_max=float(max(eq)),outside_fit_fourier_max=float(max(abs(e_omitted))),real_operator_boundary_norm=float(physical_edge),
  held_number_mean_mismatch=float(abs(np.mean(N-Nr))),held_pointwise_number_mismatch=float(np.max(abs(N-Nr))),negative_Galerkin_amplitude=float(neg),
  first_pressure_harmonic=[float(h1.real),float(h1.imag)],local_pressure_delta=float(PR[np.argmin(x2)]))
R=[]
for a in (0.,-.05,.05,.15,-.15):
 for s in (.05,.2):
  z=[]
  for K in (12,24,42,60):
   r=solve(K,a,s);z.append(r);R.append(r)
  print(a,s,[(r['cutoff'],r['held_density_max'],r['first_pressure_harmonic'][0]) for r in z],flush=True)
  assert z[-1]['held_density_max']<2e-10 and z[-1]['held_number_mean_mismatch']<2e-12
  assert z[-1]['negative_Galerkin_amplitude']<8e-13
  assert abs(z[-1]['first_pressure_harmonic'][0])>.008
(D/'circle274.json').write_text(json.dumps(dict(model='gamma=1+lambda*cos(3*x)',runs=R),indent=2,sort_keys=True)+'\n')
