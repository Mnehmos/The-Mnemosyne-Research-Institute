import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp,cumulative_simpson,simpson
from scipy.optimize import brentq
from prior234 import init as source_init, y, yp, Gfun, R as RSTAR
from prior233 import rhs,step,source,diff,G,g0
DELTA=.01
def amplitude_scale(r,kind,lam):
 yy=y(r)
 if kind!='amplitude':return np.ones_like(r)
 d=1-4*lam*yy*(1-yy)
 if np.min(d)<=0:raise ValueError('smooth low branch requires strictly positive discriminant')
 return 2*(1-yy)/(1+np.sqrt(d))
def chiral_M(a,theta):return 4*a*a*np.cos(theta)
def geometry(x):
 return source_init(x,DELTA)
def new_init(x,kind,lam):
 U,theta=geometry(x); geom=U[:4].copy(); radius=U[0].real.copy();a=U[4].real.copy()
 if kind=='baseline':return U,theta
 if kind=='amplitude':U[4:]*=np.sqrt(amplitude_scale(radius,kind,lam))
 elif kind=='phase':
  M=chiral_M(a,theta)
  f=-2*(lam-1)*g0*M/radius**2
  spl=CubicSpline(x,f)
  phi=spl.antiderivative()(x)
  F=np.exp(1j*phi); U[4:6]*=F;U[6:8]*=F.conj()
 else:raise ValueError(kind)
 assert np.max(abs(U[:4]-geom))==0
 return U,theta
def initial_stress(x,U,th,kind,lam,discrete=False):
 if discrete: return np.stack(source(U,diff(U,x[1]-x[0])[0],lam*g0)[1:5])
 r=U[0].real; q=amplitude_scale(r,kind,lam);y0=y(r)
 R_x=np.sqrt(Gfun(r,DELTA))
 # Exact derivative of log(a), where the compact bump is positive. Its
 # product with a vanishes smoothly at the endpoints.
 y_r=np.zeros_like(r);inn=(r>1)&(r<2)&(y0>1e-250);y_r[inn]=yp(r[inn])
 ly=np.zeros_like(r);ly[inn]=y_r[inn]/y0[inn]
 lq=np.zeros_like(r)
 if kind=='amplitude':lq=(lam*q*q-1)*y_r/(q*(1-2*lam*y0*q))
 phase=-2*(lam-1)*g0*chiral_M(abs(U[4]),th)/r**2 if kind=='phase' else np.zeros_like(r)
 d=U*0
 d[4:6]=U[4:6]*(.5*R_x*(1/r+ly+lq)+1j*phase)
 d[6:8]=U[6:8]*(.5*R_x*(1/r+ly+lq)-1j*phase)
 return np.stack(source(U,d,lam*g0)[1:5])
def pieces(U,D,R,S,g):
 # Decompose tau_- in conformal normal frame: radial derivative, angular,
 # axial algebraic, flux. Sum must equal rho+pr-2flux exactly.
 h=U[4:].reshape(2,2,-1);hx=D[4:].reshape(2,2,-1)
 sig=np.array([1.,-1.])[:,None]
 norm=np.sum(abs(h)**2,axis=1)
 M=np.einsum('sku,sku->u',h.conj(),h[:,::-1]).real
 AA=(norm[0]-norm[1])**2-M**2
 Yh=np.array([[-1j,1j]])[:,:,None]*h[:,::-1]
 Q=np.sum(sig*np.einsum('sku,sku->su',h.conj(),Yh).real,axis=0)
 B=np.sum(sig*np.einsum('sku,sku->su',h.conj(),1j*hx[:,::-1]).real,axis=0)
 f=np.exp(-2*S); R2=R*R
 return np.array([f*(-4*B/R2),f*(2*np.exp(S)*Q/(R2*R)),f*(-8*g*AA/R2**2)])
def run_case(kind,lam,dx=.01,L=1.6,end=.58,cf=.25):
 x=(np.arange(2*round(L/dx)+1)-round(L/dx))*dx
 U,th=new_init(x,kind,lam);V,_=geometry(x)
 base=initial_stress(x,V,th,'baseline',1)
 init=initial_stress(x,U,th,kind,lam)
 if kind=='phase': assert np.max(abs((init-base)[[0,1,3]]))<2e-12
 else: assert np.max(abs((init-base)[[0,3]]))<2e-12
 ini_err=(init-base); ini_d=(initial_stress(x,U,th,kind,lam,True)-init)
 sub=abs(x)<L-.15
 n=max(80,int(np.ceil(end/(dx*cf))));dt=end/n; T=np.linspace(0,end,n+1)
 Z=[]; maxH=0.;wideH=0.;startH=0.;decomp=0.
 for j,t in enumerate(T):
  assert 2*t+.14<L
  H,a=rhs(U,dx,lam*g0,True); R,S,P,V,Rx,Sx,Px,Rxx,rho,pr,pt,flux,_,_=a
  E=np.exp(2*S)
  shifts=pieces(U,diff(U,dx)[0],R,S,lam*g0); tm=rho+pr-2*flux;tp=rho+pr+2*flux
  decomp=max(decomp,float(np.max(abs(shifts.sum(axis=0)-2*flux-tm))))
  hu=H[2].real+Rxx-2*(V*P+Sx*Rx)+4*np.pi*G*R*E*(rho+pr)
  mo=Px-Sx*P-V*Rx+4*np.pi*G*R*E*flux
  h=np.maximum(abs(hu+2*mo),abs(hu-2*mo))
  maxH=max(maxH,float(h[abs(x)<t+.08].max()));wideH=max(wideH,float(h[abs(x)<L-t-.13].max()))
  if j==0:startH=float(h[sub].max())
  profile=np.vstack([(P+Rx)/E,(P-Rx)/E,R,tp,tm,rho,pr,pt,flux,E,shifts,-2*flux])
  C=CubicSpline(x,profile,axis=1)
  Z.append(np.r_[C(-t),C(t)[:2]])
  if j<n:U=step(U,dt,dx,lam*g0)
  assert np.all(np.isfinite(U)) and U[0].real.min()>.32
 Z=np.array(Z)
 integr=-4*np.pi*G*simpson(Z[:,2,None]*Z[:,10:14],x=T,axis=0)
 err=float(integr.sum()-Z[-1,1]+Z[0,1])
 I=CubicSpline(T,Z,axis=0);vis=lambda t:float(I(t)[1]);V=Z[:,1]
 enter=np.flatnonzero((V[:-1]<0)&(V[1:]>=0))
 exit=np.flatnonzero((V[:-1]>0)&(V[1:]<=0))
 c=[brentq(vis,T[j],T[j+1],xtol=5e-15) for j in enter]
 e=[brentq(vis,T[j],T[j+1],xtol=5e-15) for j in exit]
 trans=[float(I(t)[0]) for t in c]
 rates=-4*np.pi*G*Z[:,2,None]*Z[:,10:14]
 J=CubicSpline(T,rates,axis=0).antiderivative()
 lc=(J(c[0])-J(0)) if c else None
 strict=np.flatnonzero((Z[:,0]>1e-8)&(Z[:,1]>1e-8))
 mneg=float(np.min(Z[:,5]))
 data=dict(kind=kind,lam=lam,dx=dx,dt=dt,L=L,cf=cf,end=end,theta=float(th),
     initial_analytic_max_residual=np.max(abs(ini_err),axis=1).tolist(),initial_discrete_residual_inside=np.max(abs(ini_d[:,sub]),axis=1).tolist(),
     rho_off_baseline_max=float(np.max(abs(init[0]-base[0]))),
     null_init_error=float(np.max(abs((init[0]+init[1])-(base[0]+base[1])))),
     initial_out_in=Z[0,:2].tolist(),end_out_in=Z[-1,:2].tolist(),max_in=float(V.max()),entry=c,exit=e,outgoing_at_inward_entry=trans,
     first_crossing_stress=I(c[0])[5:9].tolist() if c else None,closest_sample_two_positive=([float(T[strict[0]]),*Z[strict[0],:3].tolist()] if len(strict) else None),
     affine_intervals=[[float(I.antiderivative()(t1)[9]-I.antiderivative()(t0)[9])] for t0,t1 in zip(c,e) if t1>t0],
     entry_ledger_components=lc.tolist() if lc is not None else None,entry_ledger_error=float(lc.sum()-I(c[0])[1]+Z[0,1]) if lc is not None else None,ledger_components=integr.tolist(),ledger_error=err,raytube_null_residual=maxH,wide_null_residual=wideH,initial_geometry_null_residual=startH,
     decomposition_identity_error=decomp,min_rho_on_inward=mneg,curve=np.c_[T,Z][::max(1,n//120)].tolist())
 return data
def main():
 rows=[]
 for case in [('baseline',1),('amplitude',0),('phase',0),('phase',-1),('phase',.25),('phase',.5),('phase',.75),
              ('amplitude',-1),('amplitude',.5),('amplitude',.9),('amplitude',.98)]:
  z=run_case(*case)
  rows.append(z);print({k:v for k,v in z.items() if k!='curve'},flush=True)
 for kind,g in [('baseline',1),('amplitude',0),('phase',0)]:
  for dx,L in [(.02,1.6),(.005,1.6),(.0025,1.6),(.005,1.8)]:
   z=run_case(kind,g,dx,L)
   rows.append(z);print({k:v for k,v in z.items() if k!='curve'},flush=True)
 rows.append(run_case('phase',0,.005,1.6,.58,.125))
 Path('result.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':main()
