import numpy as np
import json
import sys
from pathlib import Path
from scipy.optimize import brentq, minimize_scalar
from concurrent.futures import ProcessPoolExecutor
c=1/np.sqrt(3.); G=2/3
def e012(z):
 z=np.asarray(z); a=np.zeros_like(z); b=a.copy(); d=a.copy()
 ix=abs(z)<1
 zz=z[ix];w=1-zz*zz; E=np.exp(1-1/w)
 a[ix]=E*zz*zz/2
 b[ix]=E*(zz-zz**3/w**2)
 d[ix]=E*(1-5*zz**2/w**2-4*zz**4/w**3+2*zz**4/w**4)
 return a,b,d
def limit(s,x=0.,lam=2.,kick=0):
 s=np.asarray(s)
 return -kick-G*s+lam*G/(2*c)*(e012(x+c*s)[1]-e012(x-c*s)[1])
def derivative(x,dx,order):
 d=np.empty_like(x)
 if order==4:
  d[2:-2]=(x[:-4]-8*x[1:-3]+8*x[3:-1]-x[4:])/(12*dx)
  d[0]=(-25*x[0]+48*x[1]-36*x[2]+16*x[3]-3*x[4])/(12*dx)
  d[1]=(-3*x[0]-10*x[1]+18*x[2]-6*x[3]+x[4])/(12*dx)
  d[-1]=(25*x[-1]-48*x[-2]+36*x[-3]-16*x[-4]+3*x[-5])/(12*dx)
  d[-2]=(3*x[-1]+10*x[-2]-18*x[-3]+6*x[-4]-x[-5])/(12*dx)
 else:
  d[1:-1]=(x[2:]-x[:-2])/(2*dx)
  d[0]=(-3*x[0]+4*x[1]-x[2])/(2*dx)
  d[-1]=(3*x[-1]-4*x[-2]+x[-3])/(2*dx)
 return d

def eval_run(arg):
 delta,lam,kick,n,box,cfl,order=arg[:7]
 fixed_h=arg[7] if len(arg)>7 else None
 h=delta**2/100. if fixed_h is None else fixed_h;jscale=h*h/delta;ts=h/np.sqrt(delta);vs=ts
 dx=1/n;samp=np.arange(-round(box*n),round(box*n)+1)*dx
 r=1+h*samp;ao,bo,do=e012(samp)
 m0=(3*np.sqrt(3)*(1-delta)/2)*r**3/(1+2*r*r)**1.5
 rho_star=(1-delta)/(8*np.pi)
 Gstar=G*(1-delta)
 K=16*np.pi*rho_star*lam*Gstar/delta
 mi=m0-K*h*h*ao
 # Exact relation rho_i= (mi)_r/(4 pi r^2).
 # For the narrow case, relative density logs preserve the perturbation before differencing.
 base_rho_log=-2.5*np.log1p((4*h*samp+2*h*h*samp*samp)/3)
 relrho_bump=-(K*h*bo/(4*np.pi*r*r*rho_star))
 li=base_rho_log+np.log1p(relrho_bump*np.exp(-base_rho_log))
 rhoi=rho_star*np.exp(li)
 Fi=1.-2*mi/r
 # Initially uniform inward kick on the evolved patch; outside can be tapered smoothly.
 ui=np.full_like(r,-kick);Wi2=Fi+jscale*ui*ui
 def D(x):
  return derivative(x,dx,order)
 def fields(z):
  Y,u,J=z
  R=r+jscale*Y
  Rp=1+jscale/h*D(Y)
  m=mi+jscale*J
  dF=2*jscale*(mi*Y/r-J)/R
  dW2=dF+jscale*(u*u-ui*ui)
  W2=Wi2+dW2
  # rho = rho_i [B_i r^2/(B R^2)]^(4/3), B=R'/W.
  ls=li+4./3*(.5*np.log1p(dW2/Wi2)-np.log1p((jscale/h)*D(Y))-2*np.log1p(jscale*Y/r))
  rho=rho_star*np.exp(ls)
  lapse=np.exp(-ls/4)
  return R,Rp,m,W2,Fi+dF,ls,rho,lapse
 def rhs(z):
  Y,u,J=z
  R,Rp,m,W2,F,ls,rho,A=fields(z)
  dU=-m/R**2-(4*np.pi/3)*rho*R - (W2/(4*h*Rp))*D(ls)
  return np.array([A*u,A*dU,-(4*np.pi/3)*A*rho*R*R*u])
 z=np.array([np.zeros_like(r),ui.copy(),np.zeros_like(r)])
 t=0.;cout=0.; records=[]; ix=abs(samp)<=2.5; mid=len(r)//2; cum_clock=0.
 dtend=.01; steps=int(np.ceil(dtend/(cfl*dx)));dt=dtend/steps
 gi=int(np.argmin(abs(samp-.85)))
 def save(k,p):
  R,Rp,m,W2,F,ls,rho,A=fields(z)
  U=vs*z[1]
  W=np.sqrt(W2)
  Fmix=F/delta
  Xp=2*(U+W)/R
  Xm=2*(U-W)/R
  # Audited equation, not enforced in the mass evolution: m_r=4πρ R²R_r.
  cons=4*np.pi*rhoi*r*r+(jscale/h)*D(z[2])-4*np.pi*rho*R*R*Rp
  extra={}
  if fixed_h is not None:
   grad=-(W2/(4*h*Rp))*D(ls)
   grav=m/R**2+(4*np.pi/3)*rho*R
   ind=int(np.argmin(np.where(ix,F,np.inf)))
   extra=dict(pressure_ratio_center=float(grad[mid]/grav[mid]),pressure_ratio_at_minF=float(grad[ind]/grav[ind]),pressure_ratio_max=float(np.max((grad/grav)[ix])),u_at_minF=float(U[ind]),minF_r=float(r[ind]),rho_gradient_proper_max=float(np.max((abs(D(ls))*np.sqrt(W2)/(h*Rp))[ix])))
  records.append(dict(**extra,s=k*.01,u=float(z[1,mid]),u_side=float(z[1,gi]),Y=float(z[0,mid]),J=float(z[2,mid]),
      minF_ratio=float(np.min(Fmix[ix])),minRp=float(np.min(Rp[ix])),rho0=float(rho[mid]),
      minrho_ratio=float(np.min(rho[ix]/rho_star)),maxrho_ratio=float(np.max(rho[ix]/rho_star)),
      theta_out_min=float(np.min(Xp[ix])),theta_in_max=float(np.max(Xm[ix])),max_constr=float(np.max(abs(cons[ix]))),
      max_density_grad_scaled=float(np.max(abs(D(ls)[ix]))),center_proper_clock=float(p),
      max_sound_chi=float(np.max(A[ix]*c*np.sqrt(W2[ix]/delta)/Rp[ix])),
      max_null_chi=float(np.max(A[ix]*np.sqrt(W2[ix]/delta)/Rp[ix]))))
 save(0,0.)
 for k in range(1,301):
  for j in range(steps):
   A1=np.exp(-fields(z)[5][mid]/4)
   a=rhs(z);b=rhs(z+dt*a/2.);cc=rhs(z+dt*b/2.);d=rhs(z+dt*cc);z+=dt*(a+2*b+2*cc+d)/6.
   A2=np.exp(-fields(z)[5][mid]/4)
   cum_clock+=dt*(A1+A2)/2
  save(k,cum_clock)
  if not np.all(np.isfinite(z[:,ix])) or records[-1]['minRp']<.25 or records[-1]['minF_ratio']<=0.:break
 ar=np.array([q['u'] for q in records]);t=np.array([q['s'] for q in records]);ke=np.flatnonzero(np.signbit(ar[1:])!=np.signbit(ar[:-1]))
 roots=[float(t[i]-ar[i]*(t[i+1]-t[i])/(ar[i+1]-ar[i])) for i in ke]
 err=float(np.max(abs(ar-limit(t,0,lam,kick)))) if fixed_h is None else None
 argmax=int(np.argmax(ar))
 # Extract sound footprints on an independent x-s grid for the reference plot.
 return dict(delta=delta,lam=lam,kick=kick,n=n,box=box,dx=dx,dt=dt,cfl=cfl,order=order,physical_unit=ts,
    u_max=float(ar[argmax]),s_peak=float(t[argmax]),u_final=float(ar[-1]),crossings=roots,max_err_limit=err,
    proper_end=float(cum_clock),minF_ratio=min(x['minF_ratio'] for x in records),minRp=min(x['minRp'] for x in records),
    max_constr=max(x['max_constr'] for x in records),end=float(t[-1]),history=records)
def main():
 args=[]
 for d in (.1,.03,.01,.003,.001,.0001):
  for k in (0.,.10,.35):
   args.append((d,2.,k,96,6,.25,4))
 for d in (.1,.01,.0001):
  args.append((d,0.,.10,96,6,.25,4))
 for n in (24,48,192):
  for d in (.1,.001):
   args.append((d,2.,.10,n,6,.25,4))
 args.extend([(.001,2.,.10,96,9,.25,4),(.001,2.,.10,96,6,.125,4),(.001,2.,.10,192,6,.25,2)])
 if '--quick' in sys.argv:args=[(.001,2.,.1,48,5,.25,4),(.1,2.,.1,48,5,.25,4),(.1,0.,.1,48,5,.25,4)]
 def stats(k):
  tt=np.linspace(0,3,12001);z=limit(tt,0,2,k)
  i=np.argmax(z);p=minimize_scalar(lambda t:-limit(t,0,2,k),bounds=(tt[i]-.002,tt[i]+.002),method='bounded',options={'xatol':1e-14})
  rr=[]
  for j in np.flatnonzero(np.signbit(z[1:])!=np.signbit(z[:-1])):
   rr.append(brentq(lambda t:limit(t,0,2,k),tt[j],tt[j+1],xtol=1e-14))
  return dict(kick=k,s_peak=float(p.x),max_u=float(-p.fun),crossings=rr,u_final=float(z[-1]))
 with ProcessPoolExecutor(max_workers=6) as ex:runs=list(ex.map(eval_run,args))
 P=Path('quick.json' if '--quick' in sys.argv else 'results.json')
 P.write_text(json.dumps(dict(limits=[stats(k) for k in (0.,.10,.35)],runs=runs),sort_keys=True,separators=(',',':'),allow_nan=False)+'\n')
 for r in runs:
  print(' '.join(str(r[k]) for k in ('delta','lam','kick','n','box','cfl','order')), 
   ' peak',round(r['u_max'],9),' crossings',np.round(r['crossings'],8),' scaled limit error',r['max_err_limit'],' C',r['max_constr'],'end',r['end'],flush=True)
if __name__=='__main__':main()
