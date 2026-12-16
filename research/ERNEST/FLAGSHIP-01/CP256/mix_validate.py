import json
import numpy as np
from scipy.optimize import minimize, differential_evolution
from model import *
from mixtures import actual_rho
W=np.array(W0);d=json.load(open('mix_probe.json'))[3]
c=np.round(np.array(d['c_by_column'])[:,-2:],5).T
a=np.round(np.array(d['c_by_column'])[:,-3:],5).T
for C in [c,a]:
 print('C',C.tolist(),flush=True)
 def compact(u,t):
  u=np.asarray(u);t=np.asarray(t);v=1-u;u,v,t=np.broadcast_arrays(u,v,t);z=W+1j*t[...,None]
  D=u[...,None]+v[...,None]*z*z
  J=D**-2@C.T;H=(z/D**2)@C.T
  Jx=(-2/D**3)@C.T;Hx=(-2*z/D**3)@C.T
  return np.sum(48*np.real(np.conj(H)*J)+32*u[...,None]*np.real(np.conj(H)*Jx-np.conj(J)*Hx),axis=-1)
 u=np.linspace(0,1,2001);t=np.linspace(0,1.902,401);mn=float('inf');state=None
 for tt in t:
  v=compact(u,tt);i=np.argmin(v)
  if v[i]<mn:mn=v[i];state=(u[i],tt)
 print('min dense compact',mn,state,flush=True)
 best=differential_evolution(lambda x:compact(*x),[(0,1),(0,1.902)],seed=256,popsize=20,tol=1e-9);print('min global optimizer not proof',best.fun,best.x.tolist(),flush=True)
 E0=np.einsum('ai,ij,aj->',C,energy(W),C)
 I=np.einsum('ai,ij,aj->',C,integral(5,.38,W),C)
 R=np.r_[0,np.geomspace(.0001,10000,4001)];L=np.concatenate(radial_launch(R,W))
 print('energy',E0,'I',I,'ratio',I/E0,'initial minimum',np.min(np.einsum('ai,kij,aj->k',C,L,C)/np.max(np.abs(L),axis=(1,2))),flush=True)
 rr=np.geomspace(.05,25,220);M=np.array([mass_proxy(z,W) for z in rr]); mv=np.einsum('ai,kij,aj->k',C,M,C)
 print('cap',max(mv)/E0,flush=True)
