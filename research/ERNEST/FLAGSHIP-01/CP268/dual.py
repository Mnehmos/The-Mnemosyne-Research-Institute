"""Signed inward-rate phase ledger and a conditional weighted derivative bound."""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
def audit(t,Q,G,N,I):
 R,S,D,V,pt,Qang,qn=Q['geom'].transpose(2,0,1)
 c=Q['cross'];a=Q['co']; dc=CubicSpline(t,c,axis=0)(t,1)
 E=np.exp(2*S);w=1/(E*R);ca=lambda z:cumulative_simpson(z,x=t,initial=0,axis=0)
 u=np.sum(np.imag(c.conj()*dc),axis=-1)
 phase_q=-4*u/(E*R**2)
 core=np.s_[2:-2,:]; raw_rate_defect=float(np.max(abs(phase_q[core]-qn[core])))
 gain=D[0]-D
 phase=16*np.pi*G*ca(w*u)
 stress=-4*np.pi*G*ca(R*qn)
 gap=phase-stress
 A=ca(w*np.sum(abs(c)**2,axis=-1));J=ca(w*np.sum(abs(dc)**2,axis=-1))
 bound=16*np.pi*G*np.sqrt(np.maximum(0,A*J))
 K=R*V
 cP=ca(np.sum(abs(c)**2,axis=-1))
 Pc=np.maximum(0.,.5*(N(I)[None,:]-N(I[None,:]-2*t[:,None])))
 cw=16*np.pi*G*np.sqrt(np.maximum.accumulate(w,axis=0)*Pc*np.maximum(0,J))
 assert np.max(cP-Pc)<1e-7
 assert np.max(np.abs(phase)-bound)<3e-7
 assert np.max(bound-cw)<3e-7
 idx=np.arange(1,len(t))
 rz_indexes=[];rxs=[]
 for j in range(len(I)):
  k=np.flatnonzero((K[:-1,j]>0)&(K[1:,j]<=0))
  if not len(k):rz_indexes.append(None);rxs.append(t[-1])
  else:
   k=int(k[0]);r=brentq(CubicSpline(t,K[:,j]),t[k],t[k+1]);rz_indexes.append(r);rxs.append(r)
 k0=len(I)//2 if len(I)>4 else 1
 def choose(x,k=k0):
  q={n:float(CubicSpline(t,b[:,k])(x))for n,b in {
   'w':w,'A':A,'J':J,'bound':bound,'initial_wedge_bound':cw,'phase_gain':phase,'stress_gain':stress,'actual_gain':gain,
   'D':D,'K':K,'lambda':ca(E),'q_tensor':qn,'q_phase':phase_q,'P_flux':cP,'P_wedge':Pc}.items()}
  q['required_derivative_budget']=float((D[0,k]/(16*np.pi*G))**2/q['A']) if q['A']>0 else None
  q['measured_over_required']=q['J']/q['required_derivative_budget'] if q['required_derivative_budget'] is not None else None
  q['t']=float(x)
  return q
 prefix=np.stack([t<=x for x in rxs],axis=1)
 s=dict(n_labels=len(I),n_outgoing_losses=sum(x is not None for x in rz_indexes),sampled_two_way=int(np.count_nonzero((D<0)&(V>0))),
  q_interior_max_error=raw_rate_defect,phase_v_tensor_max=float(np.max(abs(gap))),
  phase_v_geometry_max=float(np.max(abs(phase-gain))),tensor_v_geometry_max=float(np.max(abs(stress-gain))),
  max_gain_frac_before_loss=float(np.max(np.where(prefix,gain/D[0],-np.inf))),
  max_CS_frac_before_loss=float(np.max(np.where(prefix,bound/D[0],-np.inf))),
  start_D=float(D[0,k0]),center_first_loss=choose(rxs[k0]) if rz_indexes[k0] is not None else None,
  center_end=choose(t[-1]),center_t09=choose(.9) if t[-1]>=.9 else None)
 v=np.c_[t,D[:,k0],K[:,k0],qn[:,k0],phase_q[:,k0],gain[:,k0],phase[:,k0],stress[:,k0],A[:,k0],J[:,k0],bound[:,k0],cw[:,k0]]
 return s,v
