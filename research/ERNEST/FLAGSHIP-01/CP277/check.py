import json
from pathlib import Path
from math import factorial,comb,sqrt
import numpy as np
from scipy.special import eval_jacobi
from scipy.integrate import quad
from functools import lru_cache
S=.12
def E(q,n):return sqrt(n*(2*q-n))
def box(q,n,x):
 k=q-n; z=np.exp(-2*np.asarray(x));t=(1-z)/(1+z);s=2*np.sqrt(z)/(1+z)
 N=(-1)**k*sqrt(k*factorial(n)/factorial(q+k))/2**k*factorial(q+k)/factorial(q)
 P=eval_jacobi(n,k,k,t);Dp=(n+2*k+1)/2*eval_jacobi(n-1,k+1,k+1,t)
 u=N*s**k*P;v=N*s**k*(s*s*Dp+n*t*P)/E(q,n)
 return np.array([u,v])
def A0(p,eta):
 a=np.exp(-S*p*p)
 return a if eta is None else a/(p*p+eta*eta)
def ledger(q,eta):
 w=lambda p:float(abs(A0(p,eta))**2*np.prod(p*p+np.arange(1,q+1)**2))
 I=2*quad(w,0,np.inf,epsabs=1e-3,epsrel=2e-12)[0]
 U=2*quad(lambda p:w(p)*np.hypot(q,p),0,np.inf,epsabs=1e-3,epsrel=2e-12)[0]
 return sqrt(I), U/I
def poly(q,p,t):
 # Derivative preserves coefficient identity; Coefficient rows are powers of tanh.
 W=np.ones((1,len(p)),dtype=complex)
 for j in range(1,q+1):
  Z=np.zeros((len(W)+1,len(p)),dtype=complex)
  Z[:-1]-=1j*p*W
  Z[1:]+=j*W
  d=np.arange(1,len(W))[:,None]*W[1:]
  Z[:len(d)]-=d
  Z[2:2+len(d)]+=d
  W=Z
 return np.polynomial.polynomial.polyval(t,W),np.polynomial.polynomial.polyval(t,np.arange(1,len(W))[:,None]*W[1:])
@lru_cache(None)
def leg(M):return np.polynomial.legendre.leggauss(M)
def parts(q,p,x):
 t=np.tanh(x);P,D=poly(q,p,t)
 d=(1-t*t)*D+(1j*p[:,None]+q*t)*P
 L=np.sqrt(q*q+p*p)[:,None]
 return P,d,L
def cont(q,eta,x,T,alpha,M=240,stop=18):
 x=np.atleast_1d(x); N,_=ledger(q,eta); t,w=leg(M)
 p=stop*t+1j*alpha
 P,D,L=parts(q,p,x)
 a=A0(p,eta)[:,None]/(sqrt(2*np.pi)*N)*np.exp(1j*p[:,None]*x-1j*L*T)
 coeff=(stop*w)[:,None]*a
 u=np.sum(coeff*P,axis=0);v=np.sum(coeff*D/L,axis=0)
 h=np.sum(coeff*P*L,axis=0);j=np.sum(coeff*D,axis=0)
 f=np.array([u,v]);g=np.array([h,j])
 f0=np.zeros_like(f);g0=np.zeros_like(f)
 if eta is not None and alpha>eta:
  z=np.array([1j*eta]);P,D,L=parts(q,z,x)
  coeff=(np.pi/eta)*np.exp(S*eta*eta-eta*x-1j*L[0]*T)/(sqrt(2*np.pi)*N)
  f0=coeff*np.array([P[0],D[0]/L[0]])
  g0=f0*L[0]
 return f,g,f0,g0
def ex(q,eta):
 N,C=ledger(q,eta)
 J=np.prod(np.arange(1,q+1)+eta)
 U=np.pi/(eta*sqrt(2*np.pi)*N)*np.exp(S*eta*eta)*J
 return U,C
def energy(f,g):return np.sum((f.conj()*g).real,axis=0)
out={}
for q in (8,10):
 eta=q-4; ref=E(q,4); low=E(q,2); X=np.linspace(0,6,121)
 ar=[]; cd=[]; mesh=[]
 for pole in (eta-.8,eta,eta+.8,None):
  a=q-.6
  f,g,f0,g0=cont(q,pole,X,0.,0.,384)
  F,G,P,Q=cont(q,pole,X,0.,a,384)
  assert max(abs(f-(F+P)).flatten())<1e-7
  assert max(abs(g-(G+Q)).flatten())<1e-6
  assert abs(f[1,0])<1e-11
  f2,g2,_,_=cont(q,pole,X,0.,0.,300,20)
  err=float(max(np.max(abs(f-f2)),np.max(abs(g-g2))))
  assert err<2e-8
  mesh.append(err)
  x=np.array([7.,8.]);u,h,p,r=cont(q,pole,x,0.,a,384)
  normtail=(u+p)[0]
  if pole is not None:
   U,C=ex(q,pole)
   delta=max(abs(normtail*np.exp(pole*x)/U-1))
   assert delta<.005
   ar.append(dict(pole=pole,tail_error=float(delta),signed_energy=C,ratio_exponent=2*(eta-pole)))
  else:
   ar.append(dict(pole=None,scaled_upper_tail=np.abs(normtail*np.exp(eta*x)).tolist(),signed_energy=ledger(q,pole)[1]))
  cd.append(float(max(abs(f-(F+P)).flatten())))
 U,C=ex(q,eta)
 qref=box(q,4,X); qlow=box(q,2,X)
 rn=(-1)**eta*sqrt(eta*factorial(4)/factorial(q+eta))*factorial(q+eta)/factorial(q)*comb(q,eta)
 R=U/rn
 # Independent physical-space ledger for normalized continuum:
 nodes,weights=leg(150);xx=8*(1+nodes)
 f,g,_,_=cont(q,eta,xx,0,0,384)
 nw=float(8*weights@np.sum(abs(f)**2,axis=0));ew=float(8*weights@energy(f,g))
 overlaps=[float(abs(8*weights@np.sum(f*box(q,n,xx),axis=0))) for n in (2,4,6)]
 assert abs(nw-1)<1e-8 and abs(ew-C)<1e-7 and max(overlaps)<1e-8
 A=(C-ref)/(ref-low);B=1+A
 entries=[]
 for d in (.001,.005,.015):
  c=sqrt(1-B*d*d)
  phase=np.arccos((B-R*R)*d/(2*c*R));w=d*np.exp(1j*phase)
  Z=c+w*R
  # Set lower mode ninety degrees from the matched tail to kill its mixed exponential term at t=0.
  b=1j*Z*d*sqrt(A)
  assert abs(abs(Z)-1.)<1e-14
  assert abs(c*c+abs(b)**2+d*d-1.)<1e-14
  assert abs(c*c*ref+abs(b)**2*low+d*d*C-ref)<1e-13
  # Independently check pole spinor against exact bound mode on nonasymptotic grid.
  F,G,P,Q=cont(q,eta,X,0.,q-.6,384)
  assert max(abs(P-R*qref).flatten())<9e-12
  def trial(T,Zx):
   F,G,P,Q=cont(q,eta,Zx,T,q-.6,384)
   a=box(q,4,Zx); g=box(q,2,Zx)
   follow=(c*np.exp(-1j*ref*T)*a+w*P)
   hb=c*np.exp(-1j*ref*T)*ref*a+w*Q
   V=b*np.exp(-1j*low*T)*g+w*F
   HV=b*np.exp(-1j*low*T)*low*g+w*G
   return energy(V,HV)+np.sum((follow.conj()*HV+V.conj()*hb).real,axis=0)
  # Relative-density mismatch uses separated quadratic terms, not two nearly equal large numbers.
  for T in (0.,.45):
   e=trial(T,X)
   dq=np.array([6.,7.,8.]); y=trial(T,dq)
   frac=y/energy(box(q,4,dq),ref*box(q,4,dq))
   assert np.max(abs(frac))<1e-6
   assert max(abs(e))>1e-7
   entries.append(dict(d=d,time=T,continuum_probability=d*d,lower_probability=float(abs(b)**2),reference_probability=c*c,tail_condition=float(abs(Z)**2-1),density_at_center_diff=float(e[0]),peak_finite_x_defect=float(max(abs(e))),far_relative_mismatch=frac.tolist()))
 out[q]=dict(ref=ref,low=low,cont_mean=C,pole_to_bound_amplitude=R,space_norm=nw,space_energy=ew,overlaps=overlaps,controls=ar,contour_discrepancies=cd,quad_discrepancies=mesh,matched=entries)
print(json.dumps(out,indent=2))
Path('results.json').write_text(json.dumps(out,indent=2)+'\n')
