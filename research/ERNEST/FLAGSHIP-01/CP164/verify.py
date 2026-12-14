import numpy as np
from pathlib import Path
import json
from scipy.optimize import minimize_scalar
from scipy.integrate import trapezoid
I=np.eye(2,dtype=complex); Z=np.zeros((2,2),complex)
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
g=np.array([np.block([[I,Z],[Z,-I]])]+[np.block([[Z,s],[-s,Z]]) for s in pauli])
g5=1j*g[0]@g[1]@g[2]@g[3]
eta=np.diag([1.,-1.,-1.,-1.]) # standard +--- Clifford convention for flat trace recheck
assert np.max(np.abs(np.einsum('aij,bjk->abik',g,g)+np.einsum('bij,ajk->abik',g,g)-2*eta[:,:,None,None]*np.eye(4)))<1e-14
def spinors(p,m):
 e=np.sqrt(m*m+p@p); q=np.einsum('a,aij->ij',p,pauli)/(e+m)
 return np.r_[e,p],np.sqrt(e+m)*np.vstack([I,q]),np.sqrt(e+m)*np.vstack([q,I])
def bilinear(U,V,op): return U.conj().T@g[0]@op@V
def axial(U,V): return np.array([bilinear(U,V,r@g5) for r in g])
rng=np.random.default_rng(164)
err=np.zeros(4)
smallest=np.inf
for _ in range(256):
 m=float(rng.uniform(.03,2.)); a,b=rng.uniform(-2,2,(2,3))
 p,U,V=spinors(a,m);t,W,X=spinors(b,m)
 q=p-t; Q=p+t
 P=bilinear(U,W,1j*g5); PP=bilinear(U,X,1j*g5)
 D=(eta@q)@axial(U,W).reshape(4,-1)
 DD=(eta@Q)@axial(U,X).reshape(4,-1)
 sp=-q@eta@q; ti=Q@eta@Q
 smallest=min(smallest,sp)
 assert sp>=-1e-13 and ti>=4*m*m-1e-13
 msum=lambda z:np.vdot(z,z).real
 e=[abs(msum(P)-2*sp),abs(msum(PP)-2*ti),abs(msum(D)-4*m*m*msum(P)),abs(msum(DD)-4*m*m*msum(PP))]
 err=np.maximum(err,e)
assert max(err)<1e-10
cases=[]
for m in [.07,1.,3.]:
 for M in [.05,1.,6.]:
  for L in [.05,1.,10.]:
   det=lambda K:np.hypot(K,M)+np.hypot(L-K,m)-np.hypot(L,m)
   r=minimize_scalar(det,bounds=(0,2*L),method='bounded',options={'xatol':1e-12})
   k0=M*L/(M+m); gap=np.hypot(L,M+m)-np.hypot(L,m)
   assert abs(r.fun-gap)<1e-10 and abs(r.x-k0)<1e-5
   violation=-np.inf
   for _ in range(1000):
    a,b=rng.normal(size=(2,3));a*=L*rng.uniform()**(1/3)/np.linalg.norm(a);b*=L*rng.uniform()**(1/3)/np.linalg.norm(b)
    d=np.sqrt(M*M+sum((a-b)**2))-abs(np.sqrt(m*m+a@a)-np.sqrt(m*m+b@b))
    violation=max(violation,gap-d)
   assert violation<=1e-10
   cases.append(dict(m=m,M=M,Lambda=L,gap=float(gap),min_differential=float(r.fun),k_star=k0,optimizer_k=float(r.x),sample_max_violation=float(violation)))
# Independent one-mode Gaussian integration, near worst detuning on the compact ball.
m=1.;M=1.;L=10.;kgap=M*L/(M+m)
delta=np.hypot(L,M+m)-np.hypot(L,m)
gains=[]
for tau in [1.,3.,10.]:
 t=np.linspace(-10*tau,10*tau,20001)
 y=np.exp(-.5*(t/tau)**2+1j*delta*t)
 numeric=abs(trapezoid(y,t))/(tau*np.sqrt(2*np.pi))
 exact=np.exp(-.5*(tau*delta)**2)
 assert abs(numeric-exact)<1e-12
 gains.append(dict(window=tau,delta=delta,k_star=kgap,numeric=float(numeric),exact=float(exact)))
# Screen versus unpropagated contact: sweep physical spacelike transfer.
screen=[]
for Q in [.01,.1,1.,3.,10.,100.]:
 S=1/(1+Q**2)
 independent=1-Q**2/(1+Q**2)
 assert 0<S<=1 and abs(S-independent)<1e-14
 screen.append([Q,S])
result=dict(max_bilinear_abs_errors=err.tolist(),smallest_random_spacelike=smallest,
    rtol_note='pin exact checks to tests, not nonlinear collapse convergence',detuning_cases=cases,gaussian=gains,screen=screen)
Path('result.json').write_text(json.dumps(result,indent=2)+'\n')
print('256 spinor tests, 27 detuning minimizations and 27000 random pairs verified.')
print('Max spin/Ward check absolute error:',max(err))
print('Example detuning and Gaussian amplitudes:',gains)
