import numpy as np
from numpy import pi
from scipy.integrate import solve_ivp,simpson,cumulative_simpson
from scipy.linalg import svd
from scipy.interpolate import CubicSpline
from scipy.special import spherical_jn
from scipy.optimize import brentq
from pathlib import Path
import json
import contextlib, io, sys
from tempfile import TemporaryDirectory
import os
# Frozen CP232 direct gamma formulation has a self-test and writes result.json on import.
# Run its initialization in a temporary directory and suppress only generated logs.
ancestor=Path(__file__).resolve().parent/"parent"
sys.path.insert(0,str(ancestor))
with TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
 cwd=os.getcwd()
 try:
  os.chdir(tmp)
  from prior232 import direct
 finally:
  os.chdir(cwd)
G=.1; eta=.75; g0=-1.5*pi*G; theta=.65
Smin=1.62; Smax=1.70
def bump(r):
 w=(r-1)*(2-r)
 return np.exp(np.where(w>0,4-1/np.where(w>0,w,1),-np.inf))
def P(r,beta):
 return -beta*r/(1+(r/1.5)**2)**1.5
def model(x,kappa,beta,flat=False):
 # t=0 from CP251, independent geometry integration in proper x.
 def der(v,y):
  R,m,ph=y; F=1-2*G*m/R+P(R,beta)**2 if R>0 else 1
  d=np.tan(theta)**2/abs(g0)*eta*bump(R)**2
  return [np.sqrt(F),4*pi*d*(1-kappa/2)*np.sqrt(F),-.5*kappa*np.tan(theta)/max(R,1)]
 if not flat:
  sol=solve_ivp(der,(0,x[-1]),[0,0,0],rtol=4e-13,atol=5e-14,dense_output=True,max_step=.035)
  assert sol.success
  R,m,phi=sol.sol(x); Rx=np.sqrt(1-2*G*np.divide(m,R,out=np.zeros_like(R),where=R>0)+P(R,beta)**2)
 else:
  R=x.copy(); Rx=np.ones_like(R);m=np.zeros_like(R)
  phi=-.5*kappa*np.tan(theta)*np.log(np.maximum(R,1))
 amp=np.sqrt(R*np.sin(theta)*eta/(8*abs(g0)*np.cos(theta)**2))*bump(R)
 w=(R-1)*(2-R)
 lp=np.divide(.5,R,out=np.zeros_like(R),where=R>0)+np.divide(3-2*R,w*w,out=np.zeros_like(R),where=w>0)
 phix=-.5*kappa*np.tan(theta)/np.maximum(R,1)
 a=amp*np.exp(1j*phi); b=-1j*a*np.exp(1j*theta)
 z=Rx*lp+1j*phix
 return R,m,np.stack([a,b]),np.stack([a*z,b*z])
def dens(R,c,dc):
 a,b=c; ax,bx=dc
 D0=np.zeros_like(R)
 one=np.divide(1,R,out=D0.copy(),where=R>0)
 pr=4*one**2*(np.conj(a)*bx-np.conj(b)*ax).real
 pt=4*one**3*(np.conj(a)*b).real
 return pr+2*pt,pr,pt
def Tstats(R,c,dc):
 ro,pr,pt=dens(R,c,dc); q=ro+pr
 def paired(v): return np.stack([np.stack([v[0],1j*v[1]]),np.stack([v[0].conj(),-1j*v[1].conj()])])
 zz=paired(c); dz=paired(dc)
 ids=np.flatnonzero((R>.7)&(R<3))[::max(1,round(.06/(R[1]-R[0])))]
 t=np.array([direct(zz[:,:,i],dz[:,:,i],R[i],0.,0.)[0] for i in ids])
 e=np.array([ro[ids],pr[ids],pt[ids],0.*ro[ids]]).T-t[:,[0,3,2,0],[0,3,2,3]]
 check=float(np.max(abs(e)))
 assert check<3e-12
 ii=(R>=Smin)&(R<=Smax)
 pk=np.max(abs(ro))
 mask=(R>.1)&(R<5)&(abs(ro)>pk*.005)
 return dict(gamma_error=check,band_rho=[float(min(ro[ii])),float(max(ro[ii]))],band_q=[float(min(q[ii])),float(max(q[ii]))],
   band_dec=float(min((ro-np.maximum(abs(pr),abs(pt)))[ii])),nonvac_min_q=float(min(q[mask])),nonvac_min_rho=float(min(ro[mask])),nonvac_min_angular_NEC=float(min((ro+pt)[mask])))
def basis(x,L,N):
 k=np.arange(1,N+1)*pi/L; z=x[:,None]*k[None,:]
 A=np.sqrt(2/L)*np.sin(z); B=np.sqrt(2/L)*z*spherical_jn(1,z)
 # dA_k/dx = k cos(kx); dB_k/dx=k A_k−B_k/x, stable boundary
 dA=np.sqrt(2/L)*np.cos(z)*k[None,:]
 dB=A*k[None,:]-np.divide(B,x[:,None],out=np.zeros_like(B),where=x[:,None]>0)
 return k,A,B,dA,dB
def grid(L,dx):
 n=round(L/dx);n+=n%2; x=np.linspace(0,L,n+1)
 w=np.ones(n+1)*((x[1]-x[0])/3); w[1:-1:2]*=4;w[2:-1:2]*=2
 return x,w
def positive(x,R,wa,A,B,k,seed,flat=False,keep=True):
 W=np.divide(1,R,out=np.zeros_like(R),where=R>0)-np.divide(1,x,out=np.zeros_like(x),where=x>0)
 blocks=A.T@((wa*W)[:,None]*B)
 blocks[np.diag_indices_from(blocks)]+=k
 if flat:
  U=V=np.eye(len(k));sing=k
 else:
  U,sing,Vh=svd(blocks,full_matrices=False,check_finite=False,lapack_driver='gesdd');V=Vh.T
 sv=U.T@seed[0];tv=V.T@seed[1]
 pp=(sv+tv)/np.sqrt(2)
 mm=(sv-tv)/np.sqrt(2)
 Epos=float(np.dot(sing,abs(pp)**2));Eneg=float(np.dot(sing,abs(mm)**2))
 ret=np.stack([U@(pp/np.sqrt(2)),V@(pp/np.sqrt(2))]) if keep else None
 neg=float(np.linalg.norm(mm)**2);pos=float(np.linalg.norm(pp)**2)
 return ret,dict(negative=neg,positive=pos,negfrac=neg/(neg+pos),box_gap=min(sing),signed_energy=Epos-Eneg,positive_energy=Epos,negative_abs_energy=Eneg,last_weight=float(np.sum(abs(seed[:,-min(8,len(k)):])**2)),svd_layout=float(np.max(np.abs(blocks@V[:,:4]-U[:,:4]*sing[:4]))))
def continuum(x,w,c,K=70.):
 # Flat independent continuous Fourier-Bessel transform on k>0 without finite box.
 kk,kw=grid(K,.022);z=kk[:,None]*x[None,:]
 U=np.sqrt(2/pi)*np.sin(z)@(w*c[0])
 L=np.sqrt(2/pi)*(z*spherical_jn(1,z))@(w*c[1])
 pos=np.dot(kw,abs(U+L)**2)/2; neg=np.dot(kw,abs(U-L)**2)/2
 ep=np.dot(kw*kk,abs(U+L)**2)/2; em=np.dot(kw*kk,abs(U-L)**2)/2
 return dict(norm=float(pos+neg),negfrac=float(neg/(pos+neg)),signed_energy=float(ep-em))
def geometry(x,c,dc,beta):
 # Initial constraints for arbitrary conjugate chiral pair, with zero net radial momentum flux.
 a,b=c; ax,bx=dc
 alpha=CubicSpline(x,4*(np.conj(a)*bx-np.conj(b)*ax).real)
 tau=CubicSpline(x,8*(np.conj(a)*b).real)
 # R_x=sqrt(1−2Gm/R+P²), m_x=4pi*(alpha+tau/R)*R_x.
 # Near regular origin alpha ~ x², tau ~ x³; divide only R>0.
 def der(v,y):
  R,m=y;F=1-2*G*m/R if R else 1.
  rx=np.sqrt(max(0,F+P(R,beta)**2))
  return [rx,4*pi*(alpha(v)+(tau(v)/R if R else 0))*rx]
 def event(v,y):
  R,m=y
  return 1-2*G*m/R-.03 if R else .97
 event.terminal=True;event.direction=-1
 sol=solve_ivp(der,(0,x[-1]),[0.,0.],rtol=8e-11,atol=1e-12,max_step=.025,events=event,t_eval=x)
 if not sol.success or len(sol.t)!=len(x):return None,dict(admissible=False,x_stop=float(sol.t[-1]),areal_stop=float(sol.y[0,-1]))
 R,m=sol.y; F=1-2*G*np.divide(m,R,out=np.zeros_like(R),where=R>0)
 return R,dict(admissible=True,min_F=float(min(F)),box_mass=float(m[-1]))
def diag(L,cut,dx,kappa,beta,flat=False,iterate=False):
 x,w=grid(L,dx);k,A,B,dA,dB=basis(x,L,int(L*cut/pi))
 R,m,c,dc=model(x,kappa,beta,flat)
 norm=float(np.sum(w*(abs(c[0])**2+abs(c[1])**2)));ro,_,_=dens(R,c,dc)
 Eref=float(np.dot(w,R*R*ro)/4)
 seed=np.stack([A.T@(w*c[0]),B.T@(w*c[1])])
 ret,s=positive(x,R,w,A,B,k,seed,flat)
 state=lambda co:(np.stack([A@co[0],B@co[1]]),np.stack([dA@co[0],dB@co[1]]))
 t,dt=state(ret)
 plusnorm=float(np.sum(w*np.sum(abs(t)**2,axis=0)))
 outside=(R<1)|(R>2)
 # Use support mask as diagnostic (last-bin point discretization affects threshold).
 z=np.sum(abs(t)**2,axis=0)
 s.update(L=L,k_cut=cut,kappa=kappa,beta=beta,dx=dx,flat=flat,N=len(k),norm=norm,reference_energy=Eref,
       norm_error=abs(norm-s['positive']-s['negative']),energy_error=abs(s['signed_energy']-Eref),seed_adm=float(m[-1]),projected_norm=plusnorm,
       tail_below_0p8=float(np.dot(w,z*(R<.8))/plusnorm),
       tail_above_R3=float(np.dot(w,z*(R>3))/plusnorm),
       tail_R4_5=float(np.dot(w,z*((R>4)&(R<5)))/plusnorm),
       tail_above_x4=float(np.dot(w,z*(x>4))/plusnorm),old_frozen_stress=Tstats(R,t,dt),seed_stress=Tstats(R,c,dc))
 if flat: s['halfline']=continuum(x,w,c)
 if iterate:
  response={}
  for name,scale in [('bare',1.),('equal_norm',np.sqrt(norm/s['positive'])),('equal_signed_energy',np.sqrt(Eref/s['positive_energy']))]:
   cc,dd=state(scale*ret); rn,vs=geometry(x,cc,dd,beta)
   if rn is not None:
    vs.update(Tstats(rn,cc,dd))
    _,vr=positive(x,rn,w,A,B,k,scale*ret,keep=False)
    vs['residual_negative_fraction']=vr['negfrac']
   response[name]=vs
  # Continue same positive projector in rebuilt geometry at equal reference signed proper energy;
  # seed is fixed, not projected recursively (avoids accidentally solving an unrelated eigenvector).
  rcur=R.copy(); n_steps=0; iterhist=[]
  for i in range(20):
   zret,ls=positive(x,rcur,w,A,B,k,seed)
   scale=np.sqrt(Eref/ls['positive_energy'])
   cc,dd=state(scale*zret)
   rn,M=geometry(x,cc,dd,beta)
   if rn is None:iterhist.append(M); break
   change=float(max(abs(rcur-rn)));iterhist.append(dict(**M,geometry_change=change))
   if change<2e-9:
    n_steps=i+1
    _,vp=positive(x,rn,w,A,B,k,scale*zret,keep=False)
    response['fixed_point']=dict(**M,**Tstats(rn,cc,dd),steps=n_steps,reduced_norm_fraction=float(np.sum(w*np.sum(abs(cc)**2,axis=0))/norm),residual_negfrac=vp['negfrac'],geometry_change=change,tail_norm_R3=float(np.dot(w,np.sum(abs(cc)**2,axis=0)*(rn>3))/norm))
    break
   rcur=.7*rn+.3*rcur
  if n_steps>0: response['initial_optical_note']='Stress is already negative in parts of the rebuilt slice outside the positive CP251 launch band; globally initially NEC-positive projected control not established.'
  response['iteration_log']=iterhist
  s['rebuild']=response
 return s
if __name__=='__main__':
 import sys
 args=[(8,40,.0125,.99,.025,False,True),(12,45,.0125,.99,.025,False,True),
       (12,75,.008,.99,.025,False,True),(24,45,.0125,.99,.025,False,True),
       (24,75,.00625,.99,.025,False,True),(36,45,.0125,.99,.025,False,False),
       (12,75,.008,.99,.025,True,False),(24,45,.0125,.99,.025,True,False),
       (12,55,.01,0.,.025,False,False),(12,55,.01,.90,.025,False,False),
       (12,55,.01,.99,.50,False,False)]
 if 'pilot' in sys.argv:args=args[:2]
 out=[]
 for a in args:
  r=diag(*a);out.append(r)
  print(a,r['negfrac'],r['norm_error'],r['energy_error'],r['tail_above_R3'],r.get('rebuild'),flush=True)
  Path('results.json').write_text(json.dumps(out,indent=2)+'\n')
