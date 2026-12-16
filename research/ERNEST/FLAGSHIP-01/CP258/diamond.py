"""Center-free Einstein–massless–Dirac explicit/iterated null-diamond evolution."""
import sys,json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson, simpson
sys.path.insert(0,str(Path(__file__).resolve().parent/'cp257'))
from multi import build, geom, exact, P, G
from explore253 import stress as flat_stress
SIGN=np.array([[1.,-1.],[1.,-1.]])[:,:,None]
def basis(c):
 return np.flip(c,axis=2)
def transform(c):
 # Same inverse and forward transform, eigenvectors normalized.
 return np.stack([c[:,:,0]+c[:,:,1],c[:,:,0]-c[:,:,1]],axis=2)/np.sqrt(2)
def stress(c,cx,R,S):
 """Original spinor contractions, no borrowed CP257 source function."""
 sigma_y=np.stack([-1j*c[:,:,1],1j*c[:,:,0]],axis=2)
 Q=np.sum(SIGN*np.sum((c.conj()*sigma_y).real,axis=2),axis=(0,1))
 B=np.sum(SIGN*np.sum((c.conj()*1j*basis(cx)).real,axis=2),axis=(0,1))
 A=np.sum((c.conj()*1j*cx).real,axis=(0,1,2))
 C=np.exp(-2*S)/R**2
 pr=-2*C*B; pt=C*np.exp(S)*Q/R; f=2*C*A
 return np.stack([pr+2*pt,pr,pt,f,pr*2+2*pt-2*f,pr*2+2*pt+2*f])
def az(ch):
 # H sigma_y H = -sigma_y. Algebraic angular trace source in characteristic basis.
 return 2*np.sum(SIGN*(ch[:,:,0].conj()*ch[:,:,1]).imag,axis=(0,1))*(-1.)
def wave(R,S,D,S_t_unused,x,ch,g):
 # D=R_t; x=R_x. pr and flux cancel from the mixed wave terms.
 U=(np.exp(S)/R)*az(ch)/R**2    # U=e^(2S)*p_t
 W=8*np.pi*g*R*U-(np.exp(2*S)+D**2-x*x)/R
 return W,-8*np.pi*g*U-W/R
def cp_state(alpha,beta,mode,L=30,cdx=.02):
 if mode=='spectral':
  h=build(alpha,beta,L,46,cdx,'weights')
  r=(CubicSpline(h['x'],h['R']),CubicSpline(h['x'],h['c'],axis=-1),h['diag'])
 else:
  x=np.linspace(0,10,2501); aa=alpha*exact(x,0).real
  rr=x if mode=='flat' else geom(x,aa[:,:2],aa[:,2:],beta)[0]
  r=(CubicSpline(x,rr),None,dict(alpha=alpha,beta=beta,kind=mode))
 return r
def c_real(a):
 a,b=a.transpose(1,0,2)
 return np.stack([np.stack([a,1j*b],axis=1),np.stack([a,-1j*b],axis=1)],axis=1)
def init(h,alpha,beta,mode,data,left,right):
 ra,ff,diag=data
 g=0. if mode=='flat' else G
 x=np.linspace(left,right,round((right-left)/(2*h))+1);z=(x[:-1]+x[1:])/2
 def evaluate(w):
  R=ra(w);S=np.zeros_like(w);d=P(R,beta);e=-beta*(1-2*(R/1.5)**2)/(1+(R/1.5)**2)**2.5
  co=alpha*exact(w,0).real
  if ff is None:c=c_real(co[:,:2]);cx=c_real(co[:,2:])
  else:c=c_real(ff(w));cx=c_real(ff(w,1))
  ch=transform(c);dxch=transform(cx)
  return R,S,d,e,ch,dxch
 R,S,D,V,ch,cx=evaluate(x)
 r,s,d,v,cc,ccx=evaluate(z)
 # Validate independently reduced forms against flat at launch and angular source.
 cr=transform(cc);crx=transform(ccx)
 den=stress(cr,crx,r,s)
 delta=float(np.max(abs(np.exp(2*s)*den[2]-np.exp(s)*az(cc)/r**3)))
 assert delta<3e-13,delta
 if mode=='flat':
  tr=np.sum([flat_stress(k,z) for k in alpha*exact(z,0)],axis=0)
  assert np.max(abs(tr-den))<1e-14
 W,K=wave(r,s,d,v,ra(z,1),cc,g)
 ra2=ra(z,2)
 r1=r+h*d+h*h*(ra2+W)/2
 s1=s+h*v+h*h*K/2
 # Exact first two derivatives along the original fixed-x characteristic system at launch.
 lam=np.exp(s)/r;lx=-ra(z,1)/r**2;lt=lam*(v-d/r)
 def flip(aa):return np.stack([aa[:,:,1],-aa[:,:,0]],axis=2)
 T=np.array([1.,-1.])[None,None,:,None]*SIGN[:,:,None,:]
 Z=SIGN[:,:,None,:]
 ch_t=-T*ccx+Z*lam*flip(cc)
 if ff is None:
  eps=1e-4
  cxx=transform(c_real(alpha*(exact(z+eps,0)[:,2:].real-exact(z-eps,0)[:,2:].real)/(2*eps)))
 else:cxx=transform(c_real(ff(z,2)))
 slope_t=-T*cxx+Z*lx*flip(cc)+Z*lam*flip(ccx)
 ch_tt=-T*slope_t+Z*lt*flip(cc)+Z*lam*flip(ch_t)
 ch1=cc+h*ch_t+h*h*ch_tt/2
 return (x,R,S,ch),(z,r1,s1,ch1),delta
def next_step(prev,cur,h,g,use):
 _,rp,sp,_=prev;x,r,s,c=cur
 X=(x[1:]+x[:-1])/2
 # S/E/W are the previous row at the same x and the current row at x±h.
 ra=rp[1:-1];sa=sp[1:-1]; R=(r[1:]+r[:-1])/2; S=(s[1:]+s[:-1])/2
 ch=(c[:,:,:,1:]+c[:,:,:,:-1])/2
 baseR=2*R-ra;baseS=2*S-sa;rx=(r[1:]-r[:-1])/(2*h)
 U=baseR.copy();V=baseS.copy()
 for _ in range(5 if use=='implicit' else 2):
  W,K=wave(R,S,(U-ra)/(2*h),0.,rx,ch,g)
  U=baseR+h*h*W; V=baseS+h*h*K
 c1=np.empty(ch.shape,complex)
 for k,sigma in enumerate((1.,-1.)):
  # For sigma=+1, + field comes from W, - field from E. For sigma=-1 exchange.
  l=c[:,k,:,:,][...,:-1 if sigma==1 else None] if sigma==1 else c[:,k,:,1:]
  rr=c[:,k,:,1:] if sigma==1 else c[:,k,:,:-1]
  lmet=(np.exp(s[:-1])/r[:-1]) if sigma==1 else (np.exp(s[1:])/r[1:])
  rmet=(np.exp(s[1:])/r[1:]) if sigma==1 else (np.exp(s[:-1])/r[:-1])
  ll=h*sigma*lmet/2; rr0=h*sigma*rmet/2; nn=h*sigma*np.exp(V)/U/2
  a=l[:,0]+ll*l[:,1]; b=rr[:,1]-rr0*rr[:,0]
  c1[:,k,0]=(a+nn*b)/(1+nn*nn); c1[:,k,1]=(b-nn*a)/(1+nn*nn)
 return X,U,V,c1
def cs(x,y,query,der=0):
 return CubicSpline(x,y,axis=-1)(query,der)
def calc(h,alpha,beta,args,mode='spectral',T=2.2,left=.2,right=10.,use='implicit',audit_dx=.075):
 g=0. if mode=='flat' else G
 start,second,trans=init(h,alpha,beta,mode,args,left,right)
 diag=args[2];states=[start,second];r0=args[0]
 # Extend three null steps past comparison endpoint to permit centered derivatives.
 count=round(T/h)
 for k in range(1,count+3):
  nd=next_step(states[-2],states[-1],h,g,use)
  assert min(nd[1])>0 and np.isfinite(nd[3]).all()
  states.append(nd)
 areal0=float(__import__('scipy').optimize.brentq(lambda x:r0(x)-5.,4.8,5.2))
 labels=np.array([4.9,4.999,5.,5.001,5.1,areal0]);t=np.arange(len(states))*h
 suf=[];ranges=[];stress_refs=[];charges=[];mflux=[];areas=[]
 xxcheck=np.arange(2.7,7.61,audit_dx);a,b=2.85,7.2
 for j,(x,r,s,cc) in enumerate(states):
  co=transform(cc);cx=cs(x,co,x,1)
  chi=transform(co)
  d=stress(co,cx,r,s)
  ro,pr,pt,fl,qm,qp=d
  vals=[]
  for sigma,q in [(-1,qm),(1,qp)]:
   z=labels+sigma*t[j]
   assert min(z)>min(x)+h and max(z)<max(x)-h
   vals.append(cs(x,np.stack([r,s,r*q,ro,q]),z))
  suf.append(vals)
  rho_core=ro[(x>=left+t[j]+8*h)&(x<=right-t[j]-8*h)]
  ranges.append([min(rho_core),float(max(rho_core))])
  for _ in [0]:
   ch_area=np.linspace(a,b,171)
   chiB=cs(x,chi,ch_area)
   norm=np.sum(abs(chiB)**2,axis=(1,2))
   flux=np.sum((abs(chiB[:,:,0])**2-abs(chiB[:,:,1])**2)*SIGN,axis=1)
   charges.append(np.stack([simpson(norm,x=ch_area,axis=-1),flux[:,-1]-flux[:,0]]))
  if 1<=j<=count:
   xn, rn,_,_=states[j+1];xp, rp,_,_=states[j-1]
   dd=(cs(xn,rn,xxcheck)-cs(xp,rp,xxcheck))/(2*h)
  elif j==0:dd=P(r0(xxcheck),beta)
  else:continue
  Sg=cs(x,s,xxcheck);rg=cs(x,r,xxcheck);Rx=cs(x,r,xxcheck,1)
  m=rg*(1-np.exp(-2*Sg)*(Rx*Rx-dd*dd))/(2*G)
  yy=cs(x,np.stack([ro,pr,fl]),xxcheck)
  srcm=4*np.pi*rg**2*(yy[0]*Rx-yy[2]*dd)
  mt=4*np.pi*rg**2*(yy[2]*Rx-yy[1]*dd)
  # Widest causal frame is not assigned a center or outer boundary value.
  mflux.append([m,mt]);areas.append([np.max(abs(m-m[0]-cumulative_simpson(srcm,x=xxcheck,initial=0))),np.min(np.exp(-2*Sg)*(Rx*Rx-dd*dd)),np.min(Rx)])
  if mode=='flat' and any(abs(t[j]-q)<h/4 for q in (1.9,2.1,2.2)):
   sd=alpha*exact(xxcheck,t[j]);cv=cs(x,co,xxcheck)
   stress_refs.append([t[j],np.max(abs(cv[:,0,0]-sd[:,0])),np.max(abs(cv[:,0,1]-1j*sd[:,1]))])
 z=np.array(suf);tau=t[:count+1];i1=round(1.9/h);i2=round(2.1/h)
 # Direct solution geometry via centered derivative along the null paths, with initial constrained slope exact up to interpolation.
 rtracks=z[:,:,0,:];sT=z[:,:,1,:]
 u=CubicSpline(t,rtracks,axis=0)(tau,1)*np.exp(-2*sT[:count+1])
 in0=P(r0(labels),beta)-r0(labels,1);out0=P(r0(labels),beta)+r0(labels,1)
 u[0]=np.stack([in0,out0])
 du=u-u[0]
 L=cumulative_simpson(z[:count+1,:,2,:],x=tau,axis=0,initial=0.)
 weigh=-4*np.pi*g*L
 err=du-weigh
 k=2
 rho=np.array(ranges);me=np.array(mflux);Ct=np.array(charges)[:count+1]
 Ec=Ct[:,0]-Ct[0,0]+cumulative_simpson(Ct[:,1],x=tau,axis=0,initial=0.)
 mass_time=me[:,0]-me[0,0]-cumulative_simpson(me[:,1],x=tau,axis=0,initial=0.)
 bu=np.gradient(u,tau,axis=0,edge_order=2)+4*np.pi*g*z[:count+1,:,2,:]
 out=dict(h=h,amp=alpha,beta=beta,mode=mode,scheme=use,launch=diag,labels=labels.tolist(),
  I19=(L[i1,0]/alpha**2).tolist(),I21=(L[i2,0]/alpha**2).tolist(),
  incoming_du19=du[i1,0].tolist(),incoming_du21=du[i2,0].tolist(),
  incoming_T19=float(u[i1,0,k]),incoming_T21=float(u[i2,0,k]),
  rms_closure=np.sqrt(np.mean(err[2:]**2,axis=(0,2))).tolist(),
  err19=err[i1,0].tolist(),err21=err[i2,0].tolist(),
  max_both_closure=np.max(abs(err[2:]),axis=(0,2)).tolist(),
  rel_charge=(np.max(abs(Ec),axis=0)/Ct[0,0]).tolist(),
  max_constraint_ray=np.max(abs(bu[2:-2]),axis=(0,2)).tolist(),
  mass_space_residual_max=float(np.max(np.array(areas)[:,0])) if g>0 else None,
  mass_time_residual_max=float(np.max(abs(mass_time))) if g>0 else None,
  max_incoming=float(u[:,0].max()),min_outgoing=float(u[:,1].min()),
  min_F=float(np.min(np.array(areas)[:,1])),
  region_min_rho_early=float(np.min(rho[t<=1.9+1e-12,0])),region_min_rho_through220=float(np.min(rho[:count+1,0])),
  trace_error_flat=[list(map(float,y)) for y in stress_refs],direct_transform_check=trans)
 trace=np.c_[tau,L[:,0,k]/alpha**2,du[:,0,k],weigh[:,0,k],u[:,0,k],du[:,1,k],weigh[:,1,k],u[:,1,k],rho[:count+1,0]]
 return out,trace
if __name__=='__main__':
 phase=sys.argv[1] if len(sys.argv)>1 else 'pilot'
 if phase=='pilot':cases=[(.025,.026,0,'flat'),(.025,.026,.025,'spectral'),(.0125,.026,.025,'spectral')]
 else:cases=[(h,.026,0,'flat') for h in (.0125,.00625,.003125)]+[(h,.026,.025,'spectral') for h in (.00625,.003125,.0015625)]+[(.003125,aa,0,'unprojected') for aa in (.026,.013,.0065,.00325)]
 out=[];cache={}
 for h,alpha,beta,mode in cases:
  kk=(alpha,beta,mode)
  if kk not in cache:cache[kk]=cp_state(*kk)
  q,trace=calc(h,alpha,beta,cache[kk],mode)
  print(q,flush=True);np.save(f'{phase}_{len(out)}.npy',trace);out.append(q)
  Path(f'{phase}.json').write_text(json.dumps(out,indent=2)+'\n')
