"""Conformal Einstein–Dirac radial method of lines on a finite causal annulus."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, cumulative_simpson, simpson
G=.1; eta=.75; g0=-1.5*np.pi*G
sig=np.array([1.,-1.])[:,None,None]
def bump(R):
 q=(R>1)&(R<2); w=np.where(q,(R-1)*(2-R),1)
 return np.where(q,np.exp(4-1/w),0)
def make(x, theta, g):
 def init_ode(x,z):
  R,m=z; y=eta*bump(R)**2
  amp=np.tan(theta)**2/abs(g0)*y
  R_x=np.sqrt(1-2*G*m/R)
  return [R_x,4*np.pi*amp*(1-y if g else 1)*R_x]
 sol=solve_ivp(init_ode,(x[0],x[-1]),[x[0],0],rtol=3e-13,atol=3e-14,t_eval=x,max_step=.009)
 assert sol.success and len(sol.t)==len(x)
 R,m=sol.y; a=np.sqrt(R*np.sin(theta)*eta*bump(R)**2/(8*abs(g0)*np.cos(theta)**2))
 H=np.zeros((8,len(x)),complex);H[0]=R
 H[4]=H[6]=a;H[5]=a*np.exp(1j*theta);H[7]=H[5].conj()
 return H,m
def diff(U, dx):
 D=np.zeros_like(U);E=np.zeros_like(U)
 D[...,2:-2]=(U[...,:-4]-8*U[...,1:-3]+8*U[...,3:-1]-U[...,4:])/(12*dx)
 E[...,2:-2]=(-U[...,:-4]+16*U[...,1:-3]-30*U[...,2:-2]+16*U[...,3:-1]-U[...,4:])/(12*dx**2)
 return D,E
def source(H,D,g):
 R,S,P,V=H[:4].real; R2=R*R; c=H[4:].reshape(2,2,-1); cx=D[4:].reshape(c.shape)
 GX=lambda w:w[:,::-1,:]
 Y=np.array([[-1j,1j]])[:,:,None]*GX(c)
 norm=np.sum(abs(c)**2,axis=1)
 radial=np.einsum('sku,sku->su',c.conj(),GX(c)).real
 delta=norm[0]-norm[1]; M=radial.sum(0)
 lam=np.exp(S)/R
 hc=-1j*sig*GX(cx)+sig*lam*Y-4*g/R2*(sig*delta*c-M*GX(c))
 inn=lambda a:np.einsum('sku,sku->su',c.conj(),a).real
 Q=np.sum(sig[:,0]*inn(Y),axis=0)
 B=np.sum(sig[:,0]*inn(1j*GX(cx)),axis=0)
 A=inn(1j*cx).sum(0)
 v=np.exp(-2*S)
 base=-2*B/R2-4*g*(delta**2-M**2)/R2**2
 rho=v*(base+2*lam*Q/R2); pr=v*base
 pt=v*(lam*Q/R2-4*g*(delta**2-M**2)/R2**2)
 flux=v/R2*(A-np.sum(sig[:,0]*inn(GX(hc)),axis=0))
 return hc,rho,pr,pt,flux,norm,radial
def rhs(H,dx,g,ret=False):
 R,S,P,V=H[:4].real; D,E=diff(H,dx); Rx,Sx,Px=D[:3].real; Rxx,Sxx=E[:2].real
 hc,rho,pr,pt,flux,norm,radial=source(H,D,g); C=np.exp(2*S)
 W=4*np.pi*G*R*C*(rho-pr)-(C+P**2-Rx**2)/R
 A=Rxx+W; B=Sxx-W/R-8*np.pi*G*C*pt
 q=np.vstack([P,V,A,B,-1j*hc.reshape(4,-1)]); q[:,:2]=q[:,-2:]=0
 if ret:return q,(R,S,P,V,Rx,Sx,Px,Rxx,rho,pr,pt,flux,norm,radial)
 return q
def step(U,dt,dx,g):
 a=rhs(U,dx,g); b=rhs(U+dt*a/2,dx,g); c=rhs(U+dt*b/2,dx,g); d=rhs(U+dt*c,dx,g)
 return U+dt/6*(a+2*b+2*c+d)
def simulate(dx,theta,on,cf=.25):
 x=np.linspace(.10,3.70,round(3.60/dx)+1); g=g0 if on else 0.
 h,ma=make(x,theta,g)
 tmax=.8; inner=np.round(np.arange(1.82,2.51,.04),8);outer=np.round(np.arange(.50,1.83,.04),8)
 R_init=h[0].real.copy()
 idx=np.round((np.r_[inner,outer]-x[0])/dx).astype(int); ss=np.r_[-np.ones(len(inner),int),np.ones(len(outer),int)]
 assert np.allclose(x[idx],np.r_[inner,outer])
 ns=round(tmax/dx); m=round(1/cf); dt=dx/m
 data=[]; audit=[]; tube=[]; density=[]; deep=[]
 for j in range(ns+1):
  t=j*dx
  out,v=rhs(h,dx,g,True)
  R,S,P,V,Rx,Sx,Px,Rxx,rho,pr,pt,flux,norm,radial=v; C=np.exp(2*S)
  good=(x>=x[0]+t+.08)&(x<=x[-1]-t-.08)
  horizon=(P**2-Rx**2)/C
  cen=(x>=.3+t)&(x<1.-t-.08)
  hm=out[2].real+Rxx-2*(V*P+Sx*Rx)+4*np.pi*G*R*C*(rho+pr)
  pm=Px-Sx*P-V*Rx+4*np.pi*G*R*C*flux
  ms=R*(1+horizon)/(2*G); mx=diff(ms,dx)[0]-4*np.pi*R**2*(rho*Rx-flux*P)
  cu=hm-2*pm;cv=hm+2*pm
  K=idx+ss*j
  assert np.all(x[K]>x[0]+t+.09) and np.all(x[K]<x[-1]-t-.09)
  k=rho[K]+pr[K]+2*ss*flux[K]
  data.append(np.column_stack([R[K], (P[K]+ss*Rx[K])/C[K], k, -4*np.pi*G*R[K]*k,C[K]]))
  lo=round((x[0]+t+.08-x[0])/dx); hi=round((x[-1]-t-.08-x[0])/dx)
  # Moving-cone weights for the retained 2-vector charge. Flux is integral-coordinate
  # c_s=s h_s^† X h_s, and dQ/dt=-(c_right+n_right)+(c_left-n_left).
  qbox=simpson(norm[:,lo:hi+1],x=x[lo:hi+1],axis=1)
  fbox=(sig[:,0,0]*(radial[:,lo]-radial[:,hi])-norm[:,hi]-norm[:,lo])
  audit.append([np.max(abs(cu[good])),np.max(abs(cv[good])),np.max(abs(mx[good])),
    float(np.min(rho[good])),float(np.min(-horizon[good])),float(np.max(abs(h[:2,cen].real-np.stack([x[cen],0*x[cen]])))) if np.any(cen) else 0])
  tube.append([qbox,fbox])
  i=np.argmin(np.where(good,rho,np.inf)); density.append([float(t),float(x[i]),float(R[i]),float(rho[i]),float(pr[i]),float(pt[i]),float(flux[i])])
  use=(x>=x[0]+t+.24)&(x<=x[-1]-t-.24)
  i=np.argmin(np.where(use,rho,np.inf)); deep.append([float(t),float(x[i]),float(R[i]),float(rho[i]),float(pr[i]),float(pt[i]),float(flux[i])])
  for l in range(m if j<ns else 0):h=step(h,dt,dx,g)
  assert np.all(np.isfinite(h)) and h[0].real.min()>.07
 a=np.asarray(data); aud=np.asarray(audit); tub=np.asarray(tube); tv=np.arange(ns+1)*dx
 od=cumulative_simpson(a[:,:,3],x=tv,axis=0,initial=0)
 qp=cumulative_simpson(tub[:,1],x=tv,axis=0,initial=0)
 ch=tub[:,0]-tub[0,0]-qp
 mid=[int(np.argmin(abs(inner-2.02))),len(inner)+int(np.argmin(abs(outer-.98)))]
 rays=[]
 for i,side in enumerate(ss):
  pre=a[0,i,1]
  rays.append(dict(sign=int(side),x0=float(x[idx[i]]),r_final=float(a[-1,i,0]),initial=float(pre),final=float(a[-1,i,1]),
      direction_min=float(np.min(a[:,i,1]*side)),min_tkk=float(np.min(a[:,i,2])),max_tkk=float(np.max(a[:,i,2])),
      negative_integral=float(simpson(np.maximum(0,a[:,i,3]),dx=dx)),
      positive_integral=float(simpson(np.minimum(0,a[:,i,3]),dx=dx)),
      net=float(od[-1,i]),max_net=float(np.max(od[:,i])),max_relative_net=float(np.max(od[:,i])/abs(pre))))
 return dict(theta=theta,on=on,dx=dx,dt=dt,mADM=float(ma[-1]),max_compact_init=float(np.max(2*G*ma/R_init)),
   null_residual_max=aud[:,:2].max(0).tolist(),mass_grad_residual=float(aud[:,2].max()),min_rho=float(aud[:,3].min()),
   initial_min_rho=float(aud[0,3]),density_min_event=min(density,key=lambda a:a[3]),density_inset_event=min(deep,key=lambda a:a[3]),first_rho_below_1e5=next((a for a in density if a[3]<-1e-5),None),min_F=float(aud[:,4].min()),affine_ledger_error=float(np.max(abs(a[:,:,1]-a[0,:,1]-od))),
   inner_vacuum_error=float(aud[:,5].max()),moving_charge_max_residual=np.max(abs(ch),axis=0).tolist(),
   total_chiral_initial=tub[0,0].tolist(),initial_min_inward=float(np.min(a[0,:len(inner),1])),
   global_min_direction_margin=float(min(r['direction_min'] for r in rays)),
   representative=[rays[i] for i in mid],rays=rays,
   series=[[[float(t),*a[j,i].tolist(),float(od[j,i])] for j,t in enumerate(tv)] for i in mid])
if __name__=='__main__':
 cases=[(.10,g,d,.25) for g in [True,False] for d in [.02,.01,.005]]
 cases += [(.35,True,d,.25) for d in [.02,.01,.005]]
 cases += [(.65,g,d,.25) for g in [True,False] for d in [.02,.01,.005]]
 cases +=[(.10,True,.01,.125),(0.,False,.02,.25)]
 r=[]
 for args in cases:
  z=simulate(args[2],args[0],args[1],args[3]);r.append(z)
  last={k:v for k,v in z.items() if k not in ('rays','series','representative')};print(last,flush=True)
  Path('result.json').write_text(json.dumps(r,indent=1)+'\n')
