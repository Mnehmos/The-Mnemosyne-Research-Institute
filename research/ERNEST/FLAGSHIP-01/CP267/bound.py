"""Sharp signed phase-area relaxation with a fixed start and bounded action."""
import numpy as np
from scipy.optimize import brentq
def area(L,P,r):
 L,P,r=np.broadcast_arrays(L,P,r)
 assert np.min(L)>=-1e-14 and np.min(P)>=-1e-14 and np.min(r)>=0
 W=np.maximum(0,L)*np.maximum(0,P);out=np.zeros_like(W,dtype=float)
 m=(W>0)&(r==0);out[m]=W[m]/np.pi
 m=(W>0)&(r>0);X=np.sqrt(W[m]); R=r[m]
 lo=np.zeros_like(X);hi=np.full_like(X,np.pi/2)
 for _ in range(60):
  t=(lo+hi)/2;b=R*t>X*np.cos(t);hi=np.where(b,t,hi);lo=np.where(b,lo,t)
 t=(lo+hi)/2
 # At the optimizer r*t=sqrt(LP)*cos(t), so no near-vertical tangent needed.
 out[m]=.5*W[m]/t+.5*R*X*np.sin(t)/t
 return out if out.ndim else float(out)
def tri(L,P,r):return r*np.sqrt(np.maximum(0,L*P))+.5*L*P
