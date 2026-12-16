import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'parent'))
from run import source
from prepare import construction,P,G,direct
from explore253 import fa,stress
import numpy as np,json
from scipy.integrate import cumulative_simpson,simpson
from scipy.interpolate import CubicSpline
T=.0+2.4
PAR=np.array([-1,1,-1,1,-1,1,-1,1])[:,None]
def dif(H,dx):
 Z=np.c_[PAR*H[:,2:0:-1],H]
 D=np.zeros_like(H);E=np.zeros_like(H)
 D[:,:-2]=(Z[:,:-4]-8*Z[:,1:-3]+8*Z[:,3:-1]-Z[:,4:])/(12*dx)
 E[:,:-2]=(-Z[:,:-4]+16*Z[:,1:-3]-30*Z[:,2:-2]+16*Z[:,3:-1]-Z[:,4:])/(12*dx*dx)
 return D,E
def rhs(H,dx,g,scheme,ret=False):
 D,E=dif(H,dx);R,S,Pm,V=H[:4].real; Rx,Sx,Px=D[:3].real
 Rxx,Sxx=E[:2].real
 Y=H.copy();Y[0,0]=1.
 hc,rh,pr,pt,f,nn,jj=source(Y,D,0.)
 C=np.exp(2*S);f[0]=0;nn[:,0]=jj[:,0]=0
 # Symmetry-extrapolated stress limit; use analytic center form for stress.
 for A in [rh,pr,pt]:A[0]=(4*A[1]-A[2])/3
 hc[:,:,0]=0.
 defect=C+Pm**2-Rx**2
 # Equivalent on a regular continuum solution; alternative smooth local widths test off-shell sensitivity.
 rr=R[1:]
 v=defect[1:]-(defect[0]*np.exp(-(rr/scheme)**4) if scheme else 0.)
 W=np.zeros_like(R)
 W[1:]=4*np.pi*g*rr*C[1:]*(rh-pr)[1:]-v/rr
 Ptt=Rxx+W
 Vtt=np.zeros_like(R);Vtt[1:]=(Sxx-8*np.pi*g*C*pt)[1:]-W[1:]/rr
 Vtt[0]=(4*Vtt[1]-Vtt[2])/3
 q=np.vstack([Pm,V,Ptt,Vtt,-1j*hc.reshape(4,-1)]);q[:,-2:]=0;q[[0,2,4,5,6,7],0]=0
 if ret:return q,(R,S,Pm,V,Rx,Sx,Px,Rxx,rh,pr,pt,f,nn,jj,defect[0])
 return q
def step(h,dt,dx,g,sc):
 a=rhs(h,dx,g,sc);b=rhs(h+dt*a/2,dx,g,sc);c=rhs(h+dt*b/2,dx,g,sc);d=rhs(h+dt*c,dx,g,sc)
 return h+dt/6*(a+2*b+2*c+d)
def one(dx,cfl,amp,beta,outer,scheme,flat=False,init=None):
 L=20;cut=60
 x=np.linspace(0,outer,round(outer/dx)+1);dt=dx/cfl
 if not flat:
  s,r=init if init else construction(L,cut,.01,amp,beta)
  assert s and r['min_initial_ca_dec']>0 and r['min_initial_path_dec']>0
  xi=s['x'];R=CubicSpline(xi,s['R'])(x)
  c=CubicSpline(xi,s['c'],axis=1)(x);p=P(R,beta);ex=-beta*(1-2*(R/1.5)**2)/(1+(R/1.5)**2)**2.5
  g=G
 else:
  g=0.; beta=0.;R=x.copy();c=amp*(fa(1,x,0)+40*fa(5,x,0))[:2].real;p=np.zeros_like(x);ex=p.copy()
 a,b=c
 H=np.zeros((8,len(x)),complex);H[0]=R;H[2]=p;H[3]=ex;H[4:]=np.array([a,1j*b,a,-1j*b]);H[[0,2,4,5,6,7],0]=0
 _launch=np.linspace(2.70,2.90,25); fw=np.array([-1,1])[:,None]
 N=round(T/dx); tc=np.arange(N+1)*dx
 tr=[]; event=[]; constraints=[];flatdiff=[];ch=[]; gma=[]
 for k,t in enumerate(tc):
  hh,dat=rhs(H,dx,g,scheme,True)
  R,S,Pm,V,Rx,Sx,Px,Rxx,rh,pr,pt,f,nn,jj,d=dat
  E=np.exp(2*S);F=(Rx*Rx-Pm*Pm)/E; m=R*(1-F)/(2*G)
  good=(x<=6.0+1e-10)&(x>=.1-1e-10)
  launch=_launch[None,:]+fw*t
  assert (launch>=.1).all() and (launch<=6.).all() and outer-t>6.1
  vals=[]
  for s,zz in zip((-1,1),launch):
   def q(a):return CubicSpline(x,a)(zz)
   vals.append([q((Pm+s*Rx)/E),q(-4*np.pi*g*R*(rh+pr+2*s*f)),q(rh+pr+2*s*f),q(rh),q(R)])
  tr.append(vals)
  h=hh[2].real+Rxx-2*(V*Pm+Sx*Rx)+4*np.pi*g*R*E*(rh+pr)
  m2=Px-Sx*Pm-V*Rx+4*np.pi*g*R*E*f
  mc=np.max(abs(dif(np.vstack([m,np.zeros_like(H[1:])]),dx)[0][0,good]-4*np.pi*R[good]**2*(rh[good]*Rx[good]-f[good]*Pm[good]))) if g else 0.
  constraints.append([max(abs(h[good]-2*m2[good])),max(abs(h[good]+2*m2[good])),mc,min(F[good]),abs(d),min(Rx[good])])
  j=int(round(6/dx)); ch.append([simpson(nn[:,:j+1].sum(0),x=x[:j+1]),jj[0,j]-jj[1,j]])
  inds=np.where((x>=.72-1e-10)&(x<=.83+1e-10))[0]
  if len(inds):
   event.append([t,max((rh+pr-2*f)[inds])/amp**2,min((rh+pr-2*f)[inds])/amp**2,min(rh[inds])/amp**2,min((rh+pr+2*f)[inds])/amp**2,min(R[inds]),max(R[inds])])
  if flat and k%max(1,N//12)==0:
   compare=(x>.2)&(x<6.0)
   analytic=amp*(fa(1,x[compare],t)+40*fa(5,x[compare],t))
   da=np.max(abs(H[4,compare]-analytic[0]));db=np.max(abs(H[5,compare]-1j*analytic[1]))
   flatdiff.append([float(t),float(max(da,db)/amp)])
  if k%max(1,N//8)==0:
   D=dif(H,dx)[0]
   jj0=np.where((x>.7)&(x<.85))[0][::max(1,round(.04/dx))]
   for i in jj0:
    c1=H[4:,i].reshape(2,2);d1=D[4:,i].reshape(2,2)
    TT,_=direct(c1,d1,R[i],S[i],0.)
    gma.append(max(abs(TT[0,0]-rh[i]),abs(TT[3,3]-pr[i]),abs(TT[2,2]-pt[i]),abs(TT[0,3]-f[i])))
  for j in range(cfl if k<N else 0):
   H=step(H,dt,dx,g,scheme)
  if not np.isfinite(H).all() or min(H[0,1:].real)<0 or np.max(np.abs(H[1:4,:]))>40:
   return dict(dx=dx,cfl=cfl,amp=amp,outer=outer,scheme=scheme,flat=flat,failed=True,stop=float(t),rows=event[::max(1,round(.025/dx))])
 Z=np.asarray(tr);qi=Z[:,:,1,:]; led=cumulative_simpson(qi,x=tc,axis=0,initial=0.)
 ud=Z[:,:,0,:];acc=ud-ud[0]
 cc=np.asarray(ch);cerror=cc[:,0]-cc[0,0]+cumulative_simpson(cc[:,1],x=tc,initial=0.)
 audit=np.asarray(constraints)
 ev=np.asarray(event); neg=(ev[:,1]<0)&(ev[:,3]>0)&(ev[:,4]>0)
 band=(ev[:,0]>=1.96-1e-10)&(ev[:,0]<=2.02+1e-10)
 rel=led[:,0,:]/np.abs(ud[0,0,:])
 return dict(dx=dx,cfl=cfl,amp=amp,outer=outer,scheme=scheme,flat=flat,constraints=audit[:,:3].max(0).tolist() if not flat else audit[:,:2].max(0).tolist()+[None],min_F=float(audit[:,3].min()),conical=float(audit[:,4].max()),min_Rx=float(audit[:,5].min()),max_gamma=float(max(gma)),max_charge_error=float(max(abs(cerror))),
  affine_error=float(max(abs(led-acc).flat)),max_incoming=float(ud[:,0,:].max()),min_outgoing=float(ud[:,1,:].min()),max_signed_rel=float(rel.max()),best_final_signed_rel=float(rel[-1].max()),
  max_prefix_after_first=float(rel[1:].max()),ray_negative=float(Z[:,0,2,:].min()/amp**2),inward_ray_normal_at_neg=float(Z[:,0,3,:][np.unravel_index(Z[:,0,2,:].argmin(),Z[:,0,2,:].shape)]/amp**2),
  box_verified_count=int(neg.sum()),box_window=[float(ev[neg,0].min()),float(ev[neg,0].max())] if any(neg) else None,
  prescribed_flat_window=[float(ev[band,1].max()),float(ev[band,3].min()),float(ev[band,4].min())],
  flat_error=float(max(t[1] for t in flatdiff)) if flatdiff else None,rows=event[::max(1,round(.025/dx))])
if __name__=='__main__':
 specs=[(.025,4,.05,0.,10.,.3,True),(.0125,4,.05,0.,10.,.3,True),(.00625,4,.05,0.,10.,.3,True),(.025,4,.05,.025,10.,.30,False),(.0125,4,.05,.025,10.,.30,False),(.00625,4,.05,.025,10.,.30,False),(.0125,8,.05,.025,10.,.30,False),(.0125,4,.05,.025,10.,0.,False),(.0125,4,.05,.025,9.,.45,False),(.0125,4,.10,.025,10.,.30,False),(.0125,4,.16,.025,10.,.30,False),(.0125,4,.20,.025,10.,.30,False)]
 out=[]; cache={}
 if 'pilot' in sys.argv:specs=specs[:3]
 for p in specs:
  if not p[-1] and p[2] not in cache:cache[p[2]]=construction(20,60,.01,p[2],p[3])
  r=one(*p,init=cache.get(p[2]));r['preparation_box']=20. if not p[-1] else None;out.append(r)
  print(p,{k:v for k,v in r.items() if k!='rows'},flush=True)
  Path('evolution.json').write_text(json.dumps(out,indent=2)+'\n')
 if 'pilot' not in sys.argv:
  b=construction(32,48,.016,.05,.025)
  r=one(.0125,4,.05,.025,10.,.30,False,init=b);r['preparation_box']=32.;out.append(r)
  Path('evolution.json').write_text(json.dumps(out,indent=2)+'\n')
  print('large-prep-box', {k:v for k,v in r.items() if k!='rows'},flush=True)
