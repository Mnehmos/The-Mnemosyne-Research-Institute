import json
from math import factorial, comb, sqrt
from pathlib import Path
import numpy as np
from scipy.integrate import fixed_quad
from scipy.special import eval_jacobi
def E(q,n): return sqrt(n*(2*q-n))
def uv(q,n,x):
 k=q-n; z=np.exp(-2*np.asarray(x)); t=(1-z)/(1+z); s=2*np.sqrt(z)/(1+z)
 N=(-1)**k*sqrt(k*factorial(n)/factorial(q+k))/2**k*factorial(q+k)/factorial(q)
 P=eval_jacobi(n,k,k,t)
 dP=.5*(n+2*k+1)*eval_jacobi(n-1,k+1,k+1,t)
 u=N*s**k*P
 v=N*s**k*(s*s*dP+n*t*P)/E(q,n)
 return np.array([u,v])
def normdot(q,n,m):
 def dots(t):
  x=np.arctanh(t)
  return (uv(q,n,x)*uv(q,m,x)).sum(axis=0)/(1-t*t)
 return fixed_quad(dots,0,1,n=128)[0]
def coeff(q,n):
 k=q-n
 c=(-1)**k*sqrt(k*factorial(n)/factorial(q+k))*factorial(q+k)/factorial(q)*comb(q,k)
 return E(q,n)*c*c*(1+(n/E(q,n))**2)
def state(q,x,amp,ph):
 w=(E(q,6)-E(q,4))/(E(q,6)-E(q,2))
 modes=[uv(q,n,x) for n in (2,4,6)]
 cs=[amp*np.exp(1j*ph)*sqrt(w),sqrt(1-amp*amp),amp*np.exp(1j*ph)*sqrt(1-w)]
 a=sum(c*u for c,u in zip(cs,modes))
 b=sum(c*E(q,n)*u for c,n,u in zip(cs,(2,4,6),modes))
 return a,b,w
R={}
X=np.linspace(0,7,1401)
for q in (8,10):
 k=q-6
 norms=[[float(normdot(q,n,m)) for m in (2,4,6)] for n in (2,4,6)]
 assert np.max(np.abs(np.array(norms)-np.eye(3)))<5e-12
 rv={}
 for h in (.004,.002,.001):
  errs=[]
  for n in (2,4,6):
   u,v=uv(q,n,X);drv=(uv(q,n,X+h)-uv(q,n,X-h))/(2*h)
   hu=-drv[1]+q*np.tanh(X)*v;hv=drv[0]+q*np.tanh(X)*u
   errs.append(float(np.max(np.maximum(abs(hu-E(q,n)*u),abs(hv-E(q,n)*v)))))
  rv[str(h)]=errs
 assert max(rv['0.001'])<.001
 assert max(np.asarray(rv['0.001'])/np.asarray(rv['0.002']))<.26
 assert max(abs(uv(q,n,0)[1]) for n in (2,4,6))<1e-12
 ps=[]
 for phase in (0.,np.pi/2):
  for amp in (.1,.01,.001,1e-6):
   a,b,w=state(q,X,amp,phase); e=(a.conj()*b).real.sum(axis=0)
   o=E(q,4)*(uv(q,4,X)**2).sum(axis=0)
   y=np.array([16.,17.]);aa,bb,w=state(q,y,amp,phase);d=(aa.conj()*bb).real.sum(axis=0)
   asym=amp**2*(1-w)*coeff(q,6)*np.exp(-2*k*y)
   slope=float(np.log(d[1]/d[0]))
   assert max(abs(d/asym-1))<1e-5 and abs(slope+2*k)<1e-5
   num=x0=None
   jj=np.flatnonzero((X>=1.5)&(e>=2*o))
   if len(jj):num=float(X[jj[0]])
   x0=float(np.log(coeff(q,4)/(amp*amp*(1-w)*coeff(q,6)))/4)
   ps.append(dict(amp=amp,phase=phase,absolute_mismatch=float(max(abs(e-o))),far_slope=slope,asymptotic_rel_error=float(max(abs(d/asym-1))),numeric_2x_grid=num,diagonal_tail_equality_x=x0))
 R[q]=dict(energies=[E(q,n) for n in (2,4,6)],norms=norms,expected_exterior_slope=-2*k,differential_errors=rv,cases=ps)
Path('receipt.json').write_text(json.dumps(R,indent=2)+'\n')
print(json.dumps(R,indent=2))
from numpy.polynomial import Polynomial as Poly
def jost(q,p0,x):
 # Darboux intertwiner applied to e^(ipx), evaluate polynomial and derivative.
 B=Poly([1.])
 for j in range(1,q+1): B=Poly([-1j*p0,j])*B-Poly([1,0,-1])*B.deriv()
 B=B/np.prod(np.arange(1,q+1)-1j*p0)
 t=np.tanh(x); e=E(q,0)+np.hypot(q,p0)
 ex=np.exp(1j*p0*x); u=ex*B(t)
 v=ex*((1-t*t)*B.deriv()(t)+(1j*p0+q*t)*B(t))/e
 return np.array([u,v])
def packets(q,x):
 nodes,weights=np.polynomial.legendre.leggauss(84)
 p=1.1+.9*nodes; w=.9*weights*(1-nodes**2)**4
 psi0=np.zeros((2,len(x)),complex);psi=psi0.copy();h0=psi0.copy();h=psi0.copy()
 for a,b in zip(p,w):
  e=np.hypot(q,a);J=jost(q,a,x)+np.array([[1],[-1]])*jost(q,a,-x)
  S=np.prod((-np.arange(1,q+1)-1j*a)/(np.arange(1,q+1)-1j*a))
  F=np.array([[1],[(q+1j*a)/e]])*np.exp(1j*a*x)+S*np.array([[1],[(q-1j*a)/e]])*np.exp(-1j*a*x)
  psi+=b*J; h+=b*e*J; psi0+=b*F; h0+=b*e*F
 return psi,h,psi0,h0
QC={}
for q in (8,10):
 xx=np.array([0.,3.,5.,7.,9.,11.]);u,h,f,g=packets(q,xx)
 test=np.max(abs(u-f),axis=0)*np.exp(2*xx)
 assert abs(u[1,0])<2e-13 and max(test[1:])<1000
 QC[q]=dict(x=xx.tolist(),e=np.real(np.sum(u.conj()*h,axis=0)).tolist(),e_free=np.real(np.sum(f.conj()*g,axis=0)).tolist(),scaled_amplitude_remainder=test.tolist())
Path('continuum.json').write_text(json.dumps(QC,indent=2)+'\n')
print(json.dumps(QC,indent=2))
