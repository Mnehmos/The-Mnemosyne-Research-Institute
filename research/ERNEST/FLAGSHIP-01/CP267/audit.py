import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
from bound import area,tri
def audit(t,Z,G,start_num,lab):
 # Z columns: R,S,D,V,pt,Q, complex co/cross amplitudes from all paired fields.
 R,S,D,V,p_t,Q=Z['geom'].transpose(2,0,1)
 co=Z['co'];cross=Z['cross']
 E=np.exp(2*S);gamma=np.exp(S)/R
 c0=np.sqrt(np.sum(abs(co[0])**2,axis=-1))
 ca=lambda x:cumulative_simpson(x,x=t,axis=0,initial=0)
 # Charge flux: W'(t)=-2c² on inward boundary minus nonnegative opposite flux.
 P=ca(np.sum(abs(cross)**2,axis=-1));L=ca(gamma**2);lam=ca(E)
 Pmax=np.maximum(0.,.5*(start_num(lab)[None,:]-start_num(lab[None,:]-2*t[:,None])))
 # All t and labels are proven inside the numerical causal annulus by exterior sample checks.
 K=R*V; actual=ca(8*np.pi*G*R**2*p_t*E)
 phase=ca(-16*np.pi*G*np.sum((co.conj()*CubicSpline(t,co,axis=0)(t,1)).imag,axis=-1))
 q2=2*np.sum((co.conj()*cross).imag,axis=-1)
 phase_defect=np.max(abs(actual-phase))
 ode_error=np.max(abs((co-co[[0]])-ca(-gamma[:,:,None]*cross)))
 angular_error=np.max(abs(Q-q2))
 arr=16*np.pi*G*area(L,P,c0);wedge=16*np.pi*G*area(L,Pmax,c0)
 simple=16*np.pi*G*tri(L,Pmax,c0)
 # Standard Cauchy–Schwarz column uses accumulated norm flux budget, not sampled actual magnitude.
 early=lam-K[0]-wedge
 lamgap=K-K[0]+lam-actual
 mu=.5*(R-D*K)
 assert np.min(L)>=-1e-12
 assert np.max((P-Pmax))<1e-7
 assert np.max(abs(actual)-arr)<1e-6 and np.max(abs(actual)-wedge)<1e-6
 assert np.max(arr-wedge)<1e-7 and np.max(wedge-simple)<1e-10
 assert angular_error<4e-9,angular_error
 i=len(lab)//2 if len(lab)>4 else 1
 def interp(v,u,k=i):return float(CubicSpline(t,v[:,k])(u))
 def root(a,k=i):
  d=a[:,k];ids=np.flatnonzero((d[:-1]<0)&(d[1:]>=0))
  if not len(ids):return None
  j=ids[0];return float(brentq(CubicSpline(t,d),t[j],t[j+1]))
 cut=root(-K);dl=root(early)
 first=[]
 for k in range(len(lab)):
  a=root(-K,k=k);b=root(early,k=k);first.append([a,b])
 asn=np.array([[x if x is not None else np.nan for x in w] for w in first])
 def row(u):
  return dict(zip(('t','K','lambda','D','mu','L','P','P_cap','actual','phase','sharp_measured','sharp_wedge','triangle','R','gamma'),
                  [u]+[interp(x,u)for x in (K,lam,D,mu,L,P,Pmax,actual,phase,arr,wedge,simple,R,gamma)]))
 rec=dict(N=len(lab),phase_identity_err=float(phase_defect),co_ode_err=float(ode_error),Q_identity_err=float(angular_error),K_identity_err=float(abs(lamgap).max()),
          wedge_overrun_max=float(np.max(P-Pmax)),rel_used_at_end=float(P[-1,i]/Pmax[-1,i]),actual_loss=cut,wedge_deadline=dl,
          n_losses=int(np.isfinite(asn[:,0]).sum()),n_wedge_deadlines=int(np.isfinite(asn[:,1]).sum()),
          max_both_open=int(((D<0)&(V>0)).sum()),end=row(t[-1]),
          diagnostics={str(u):row(u) for u in (.025,.10,.9) if t[-1]>=u})
 if cut is not None:rec['first_loss']=row(cut)
 if dl is not None:rec['at_deadline']=row(dl)
 if np.any(np.all(np.isfinite(asn),axis=1)):rec['max_deadline_delay']=float(np.nanmax(asn[:,1]-asn[:,0]))
 return rec,np.c_[t,K[:,i],lam[:,i],D[:,i],mu[:,i],L[:,i],P[:,i],Pmax[:,i],actual[:,i],phase[:,i],arr[:,i],wedge[:,i],simple[:,i]]
