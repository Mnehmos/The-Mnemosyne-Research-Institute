"""Add characteristic quadrature and keep CP268's evolution and ray labels intact."""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
p=Path(__file__).resolve().parent
from importlib.machinery import SourceFileLoader
base=SourceFileLoader("parent_audit",str(p/'cp268/dual.py')).load_module()

def take(B):
 a=np.stack([B[:,0,1],B[:,1,0]],axis=1).reshape(-1,B.shape[-1]).T
 c=np.stack([B[:,0,0],B[:,1,1]],axis=1).reshape(-1,B.shape[-1]).T
 return a,c

class Mix:
 def __init__(self,I,T,dx):
  self.I=I
  low=min(I)-2*T
  high=max(I)
  self.y=np.linspace(low,high,int(np.ceil((high-low)/dx))+1)
  self.old=None
  self.e=0.
  self.g=0.
  self.a=0.
  self.rows=[]
 def add(self,x,r,s,ch,t):
  y=self.I-2*t
  q=self.y+t
  assert min(q)>x[0] and max(q)<x[-1],(t,q[[0,-1]],x[[0,-1]])
  aa,cc=take(CubicSpline(x,ch,axis=-1)(q))
  gamma=np.exp(CubicSpline(x,s)(q))/CubicSpline(x,r)(q)
  src=gamma[:,None]*aa
  a2=np.sum(abs(aa)**2,axis=-1)
  if self.old is None:
   self.initial=CubicSpline(self.y,cc,axis=0)
   self.e=np.zeros_like(src)
   self.g=np.zeros_like(gamma)
   self.a=np.zeros_like(a2)
  else:
   dt=t-self.old[0]
   self.e+=dt*(src+self.old[1])/2
   self.g+=dt*(gamma**2+self.old[2])/2
   self.a+=dt*(a2+self.old[3])/2
  self.rows.append(tuple(CubicSpline(self.y,u,axis=0)(y) for u in (self.e,self.g,self.a)))
  self.old=t,src,gamma**2,a2

def both(t,Q,G,N,I,mix):
 out,old=base.audit(t,Q,G,N,I)
 c=Q['cross'];q=len(t)
 e_int,L,PA=map(np.asarray,zip(*mix.rows[:q]))
 b=mix.initial(I[None,:]-2*t[:,None]);e=c-b
 nr=lambda z:np.sum(abs(z)**2,axis=-1)
 im=lambda a,b:np.sum(np.imag(a.conj()*b),axis=-1)
 norm=lambda z:np.sqrt(nr(z))
 d=lambda z:CubicSpline(t,z,axis=0)(t,1)
 C=16*np.pi*G
 ca=lambda z:cumulative_simpson(z,x=t,initial=0,axis=0)
 R,S,D,V=Q['geom'].transpose(2,0,1)[:4]
 w=np.exp(-2*S)/R
 dc,db,de=d(c),d(b),d(e)
 obs=C*ca(w*im(c,dc));free=C*ca(w*im(b,db))
 mix_only=C*ca(w*im(e,de))
 cross=C*ca(w*(im(e,db)+im(b,de)))
 B=w*im(b,e)
 ibp=C*(B-B[0]+ca(w*im(e,dc+db)-d(w)*im(b,e)))
 cs=C*(abs(B-B[0])+ca(w*norm(e)*(norm(dc)+norm(db))+abs(d(w))*norm(b)*norm(e)))
 src=C*ca(w*im(b+e_int,d(b+e_int)))
 Pc=np.maximum(0.,.5*(N(I)[None,:]-N(I[None,:]-2*t[:,None])))
 cflux=ca(nr(c))
 cap=L*np.maximum(0.,Pc-cflux)
 ncap=np.sqrt(np.maximum(0,cap))
 src_cs=C*(w*norm(b)*ncap+ca((w*(norm(dc)+norm(db))+abs(d(w))*norm(b))*ncap))
 phase_delta=obs-free
 health=dict(reconstruction_abs=float(np.max(norm(e-e_int))),
   ibp_error=float(np.max(abs(phase_delta-ibp))),
   additivity_error=float(np.max(abs(phase_delta-mix_only-cross))),
   mixing_cs_excess=float(np.max(abs(phase_delta)-cs)),
   causal_flux_excess=float(np.max(PA+cflux-Pc)),
   transport_bound_excess=float(np.max(nr(e_int)-L*PA)),
   wedge_bound_excess=float(np.max(nr(e_int)-cap)),
   wedge_correction_excess=float(np.max(abs(phase_delta)-src_cs)),
   independent_phase_error=float(np.max(abs(obs-src))))
 K=R*V
 times={};aux=np.stack([obs,free,phase_delta,mix_only,cross,ibp,cs,src,norm(e),norm(e-e_int),PA,cflux,Pc,L,cap,src_cs])
 keys='actual free correction mixing_only cross ibp correction_bound reconstructed_actual e_abs e_error P_co P_cross P_wedge L e2_wedge_bound wedge_correction_bound'.split()
 k0=len(I)//2 if len(I)>4 else 1
 ks=np.stack([t<=brentq(CubicSpline(t,K[:,i]),t[kk[0]],t[kk[0]+1]) if len(kk:=np.flatnonzero((K[:-1,i]>0)&(K[1:,i]<=0))) else np.ones(len(t),dtype=bool) for i in range(len(I))],axis=1)
 for k in ('center_first_loss','center_end','center_t09'):
  if out[k] is not None:
   z=out[k]['t'];times[k]=dict(zip(keys,map(float,CubicSpline(t,aux[:,:,k0],axis=1)(z))))
 out.update(health=health,transport=times,all_prefix_max_free_over_D0=float(np.max(np.where(ks,free/D[0],-np.inf))),all_prefix_max_transport_over_D0=float(np.max(np.where(ks,phase_delta/D[0],-np.inf))))
 return out,np.c_[old,aux[:,:,k0].T]

s=(p/'cp268/cp267/run.py').read_text()
def swap(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a))
 s=s.replace(a,b)
swap('from audit import audit','from __main__ import Mix,both')
swap("HERE/'parent/original261'","HERE/'cp268/cp267/parent/original261'")
swap("HERE/'parent/original241'","HERE/'cp268/cp267/parent/original241'")
swap("def finalize(t,C,n,N,G):","def finalize(t,C,n,N,G,mix):")
swap("return audit(t,dict(geom=geom,co=co,cross=cross),G,n,N)","return both(t,dict(geom=geom,co=co,cross=cross),G,n,N,mix)")
swap("   def grab(st,tt):","   mix=Mix(I,t[-1],h/2)\n   def grab(st,tt):")
swap("    x,r,s,ch=st;q=I-tt","    x,r,s,ch=st;q=I-tt\n    mix.add(x,r,s,ch,tt)")
swap('    Q=d.az(zs);pt=np.exp(-ss(q))*Q/rr(q)**3\n    return sample(zs,np.column_stack([rr(q),ss(q),rr(q,1),rr(q,1),pt,Q]))',
'    Q=d.az(zs);pt=np.exp(-ss(q))*Q/rr(q)**3\n    zsx=CubicSpline(x,ch,axis=-1)(q,1)\n    qm=d.stress(d.transform(zs),d.transform(zsx),rr(q),ss(q))[4]\n    return sample(zs,np.column_stack([rr(q),ss(q),rr(q,1),rr(q,1),pt,Q,qm]))')
swap("s,tr=audit(t[:-2],dict(geom=ge,co=co[:-2],cross=cross[:-2]),G,N,I)","s,tr=both(t[:-2],dict(geom=ge,co=co[:-2],cross=cross[:-2]),G,N,I,mix)")
swap("I=np.linspace(-.24,.24,193);A=[]","I=np.linspace(-.24,.24,193);A=[];mix=Mix(I,T[-1],dx/2)")
swap("    L0=I-t;","    mix.add(x,r,s,ch[None,:,:,:],t)\n    L0=I-t;")
swap('np.column_stack([r,s,D,V,pt,Q])','np.column_stack([r,s,D,V,pt,Q,rho+pr-2*fl])')
swap("finalize(T,A,N,I,q.G)","finalize(T,A,N,I,q.G,mix)")
swap("print(label,{k:out[k] for k in ('phase_identity_err','co_ode_err','Q_identity_err','K_identity_err','wedge_overrun_max','actual_loss','wedge_deadline','n_wedge_deadlines')},flush=True)","print(label,out['transport'].get('center_first_loss') or out['transport'].get('center_t09') or out['transport']['center_end'],out['health'],flush=True)")
swap("header='t,K,lambda,D,mu,L,P,P_cap,actual,phase,sharp_measured,sharp_wedge,triangle'",
"header='t,D,K,qn_tensor,qn_phase,gain,phase_gain,tensor_gain,weighted_charge,weighted_deriv,CS,CS_wedge,actual,free,correction,mixing_only,cross,ibp,correction_bound,reconstructed_actual,e_abs,e_error,P_co,P_cross,P_wedge,L,e2_wedge_bound,wedge_correction_bound'")
exec(compile(s,str(p/'observed_run.py'),'exec'))
