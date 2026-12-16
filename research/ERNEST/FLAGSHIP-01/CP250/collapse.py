"""CP249: invariant matter-frame turnaround vs null focusing, CP248 exact-parent solver."""
import json,csv,numpy as np,sys
from pathlib import Path
from scipy.integrate import solve_ivp,cumulative_simpson,simpson
sys.path.insert(0,str(Path(__file__).parent/'parent'))
import init_shape as sh
from vacuum import make_edge,step_edges
from init_shape import G,eta,g0,bump,diff,source,rhs,step,reverse,direct
T=.56;L=1.5;theta=.65
sh.active_phase=lambda R:sh.phase(R,'odd')
def velocities(r,b):
 a=(r/L)**2
 return -b*r/(1+a)**1.5,-b*(1-2*a)/(1+a)**2.5
def profiles(r,on):
 q=eta*bump(r)**2; a=.6*sh.active_phase(r)[0]; D=np.tan(theta)**2/abs(g0)*q/np.maximum(r,1e-10)**2
 return D*(np.cos(a)-(q if on else 0.)), -D*q if on else 0*r, D*(.5*np.cos(a)-(q if on else 0.))
def construct(x,b,on,a):
 # x starts >0 for evolution; first integrate analytically regular vacuum center via R-based map.
 def ode(r,z):
  m,_=z; p,_=velocities(r,b);F=1-2*G*m/r if r>0 else 1
  return [4*np.pi*r*r*profiles(r,on)[0],1/np.sqrt(F+p*p)]
 sol=solve_ivp(ode,[0,4.5],[0.,0.],rtol=1e-13,atol=1e-14,dense_output=True,max_step=.016)
 from scipy.optimize import brentq
 assert sol.success
 r=np.array([brentq(lambda r:sol.sol(r)[1]-v,0.,4.5,xtol=8e-15) for v in x])
 m=sol.sol(r)[0];p,pR=velocities(r,b);F=1-2*G*m/r;rr=np.sqrt(F+p*p); assert min(F)>.1
 rho,pr,pt=profiles(r,on)
 rr_x=p*pR+G*m/r**2-4*np.pi*G*r*rho
 h,hx,*_=sh.fields(r,rr,theta,a)
 H=np.zeros((8,len(x)),complex);H[0]=r;H[2]=p;H[3]=pR;H[4:]=h.reshape(4,-1)
 D=np.zeros_like(H);D[0]=rr;D[2]=pR*rr;D[4:]=hx.reshape(4,-1)
 S=source(H,D,g0 if on else 0.)
 ha=2*rr_x+4*np.pi*G*r*(rho-pr)-(1+p*p-rr*rr)/r-2*pR*p+4*np.pi*G*r*(rho+pr)
 mom=pR*rr-pR*rr+4*np.pi*G*r*S[4]
 tetr=[direct(h[:,:,i],hx[:,:,i],r[i],0.,g0 if on else 0.)[0] for i in np.where((r>1.16)&(r<1.84))[0][::4]]
 tt=np.array(tetr); inds=np.where((r>1.16)&(r<1.84))[0][::4]
 sper=max(np.max(abs(np.array(S[1:5])[:,inds].T-tt[:,[0,3,2,0],[0,3,2,3]])),np.max(abs(np.array(S[1:5])-np.array([rho,pr,pt,0*r]))))
 axs=(1+p*p-3*G*m/r)/r
 init=dict(max_c=float(max(1-F)),mass=float(sol.sol(4.5)[0]),analytic_H=float(max(abs(ha))),analytic_M=float(max(abs(mom))),stress=float(sper),
    center_x=float(sol.sol(0)[1]),min_rho=float(min(rho)),rho_pr_min=float(min(rho+pr)),
    physical_initial_fraction=float(np.mean((rho+pr)[rho>1e-4]>0)),EX=float(min((pR+2*p/r)[rho>1e-4])),vel_center=float(np.interp(1.5,r,p)),
    initial_u_accel_1p5=float(np.interp(1.5,r,axs)))
 assert max(init[k] for k in ['analytic_H','analytic_M','stress'])<2e-10
 return H,init,sol
def frame(rho,pr,f):
 e=rho+pr; d=(e-2*abs(f))*(e+2*abs(f))
 good=(e>2*abs(f)+2e-5)&(rho>2e-5)
 vel=np.divide(-2*f,e+np.sqrt(np.maximum(d,0)),out=np.zeros_like(f),where=good)
 return vel,good
def simulate(dx,b,on,a,cfl,series=False):
 x=np.linspace(.08,3.68,round(3.60/dx)+1)
 H,z,sol=construct(x,b,on,a); g=g0 if on else 0.; n=round(T/dx);k=round(1/cfl);dt=dx/k
 # Both null families, all eligible node launches in this one measured interval.
 j0=np.where((x>=1.34-1e-12)&(x<=2.30+1e-12))[0][::round(.04/dx)]
 labels=x[j0]; sg=np.repeat([-1,1],len(j0));ind=np.tile(j0,2)
 from scipy.optimize import brentq
 ed=[]
 for ix,rm in [(x[:2],0.),(x[-2:],2*G*z['mass'])]:
  mid=float(np.mean(ix));anchor=brentq(lambda r:sol.sol(r)[1]-mid,0,4.5,xtol=8e-15)
  ed.append(make_edge(T,ix,rm,anchor,lambda r:velocities(r,b)))
 assert max(np.max(abs(ed[0](0)-H[:,:2])),np.max(abs(ed[1](0)-H[:,-2:])))<4e-12
 xtrack=float(sol.sol(1.50)[1]); path_live=True; oldv=None
 fo=[]; audit=[]; charge=[]; curves=[]; rad=[]; chpaths=[]; xc=xtrack; vc0=None; q_live=True; time=np.arange(n+1)*dx
 for i,t in enumerate(time):
  ans,d=rhs(H,dx,g,True);R,S,P,V,Rx,Sx,Px,Rxx,rho,pr,pt,f,nn,jj=d;C=np.exp(2*S)
  good=(x>=x[0]+t+.12-1e-12)&(x<=x[-1]-t-.12+1e-12); ids=np.flatnonzero(good);lo,hi=ids[[0,-1]]
  mar=(Rx*Rx-P*P)/C; m=R*(1-mar)/(2*G); plus=(P+Rx)/C; minus=(P-Rx)/C
  hm=ans[2].real+Rxx-2*(V*P+Sx*Rx)+4*np.pi*G*R*C*(rho+pr)
  pm=Px-Sx*P-V*Rx+4*np.pi*G*R*C*f
  mx=diff(m,dx)[0]-4*np.pi*R**2*(rho*Rx-f*P)
  ls=ind+sg*i; assert all(good[ls])
  U=(P[ls]+sg*Rx[ls])/C[ls]; q=rho[ls]+pr[ls]+2*sg*f[ls]
  fo.append(np.c_[U,-4*np.pi*G*R[ls]*q,q,R[ls]])
  phys=(rho[good]>2e-5)&(rho[good]+pr[good]>2*abs(f[good])+2e-5)
  ev=frame(rho,pr,f); v,eligible=ev
  proper=(P+v*Rx)*np.exp(-S)/np.sqrt(1-v*v)
  nt=nn.sum(0); jt=jj[0]-jj[1]
  vq=np.divide(jt,nt,out=np.zeros_like(jt),where=nt>1e-4)
  if q_live:
   if vc0 is not None:xc+=.5*dx*(vc0+float(np.interp(xc+dx*vc0,x,vq)))
   vc0=float(np.interp(xc,x,vq)); j=np.searchsorted(x,xc)
   if not(0<j<len(x) and good[j-1] and good[j] and min(nt[j-1:j+1])>1e-4 and abs(vc0)<1-1e-7):
    q_live=False
   else:
    p0,p1,s0,r0=[float(np.interp(xc,x,w)) for w in [P,Rx,S,R]]
    chpaths.append([float(t),xc,r0,(p0+vc0*p1)*np.exp(-s0)/np.sqrt(1-vc0*vc0),float(np.interp(xc,x,nt))])

  if i==0:
   z['initial_grid_constraints']=[float(max(abs(q[good]))) for q in [hm,pm,mx]]
   # Local T_t differences plus spatial pressure profile give first proper-time energy-frame derivative.
   if not on:
    j=np.argmin(abs(R-1.5)); eps=3e-6;Hp=H+eps*ans;Hn=H-eps*ans
    fp=source(Hp,diff(Hp,dx)[0],g)[4];fn=source(Hn,diff(Hn,dx)[0],g)[4]; vt=-(fp[j]-fn[j])/(2*eps*(rho[j]+pr[j]))
    exact=(1+P[j]**2-3*G*m[j]/R[j])/R[j]
    num=ans[2,j].real-V[j]*P[j]+vt*Rx[j]
    cp=Hp[4:].reshape(2,2,-1); cm=Hn[4:].reshape(2,2,-1)
    J=lambda c:2*(np.real(np.conj(c[:,0])*c[:,1])[0]-np.real(np.conj(c[:,0])*c[:,1])[1])
    q_num=ans[2,j].real-V[j]*P[j]+(J(cp)[j]-J(cm)[j])/(2*eps*nt[j])*Rx[j]
    r0=R[j]; w=(r0-1)*(2-r0); lognR=1/r0+2*(3-2*r0)/w**2
    qref=-G*m[j]/r0**2-Rx[j]**2*lognR
    z['initial_accel_check']=dict(r=float(R[j]),reduced=float(num),predicted=float(exact),error=float(num-exact),current_reduced=float(q_num),current_predicted=float(qref),current_error=float(q_num-qref))
  if path_live:
   if oldv is not None:
    predict=xtrack+dx*oldv
    newv=np.interp(predict,x,v)
    xtrack+=.5*dx*(oldv+newv)
   oldv=float(np.interp(xtrack,x,v))
   j=np.searchsorted(x,xtrack)
   if not (0<j<len(x) and good[j-1] and good[j] and eligible[j-1] and eligible[j]):
    path_live=False
   else:
    vals=np.array([np.interp(xtrack,x,s) for s in [R,proper,rho,pr,f,plus,minus]])
    curves.append([float(t),xtrack,*vals.tolist()])
  const=[max(abs(q[good])) for q in [hm-2*pm,hm+2*pm,mx]]
  audit.append([min(mar[good]),min(rho[good]),min((rho+pr-2*abs(f))[good]),min(plus[good]),min(-minus[good]),np.sum(good&(plus>0)&(minus>0)),np.sum(good&(plus<0)&(minus<0)),*const])
  charge.append([simpson(nn[:,lo:hi+1],x=x[lo:hi+1],axis=1),np.array([1,-1])*(jj[:,lo]-jj[:,hi])-nn[:,lo]-nn[:,hi]])
  rad.append([float(t),float(np.nanmax(proper[eligible&good])) if any(eligible&good) else None,float(np.nanmin(proper[eligible&good])) if any(eligible&good) else None])
  for j in range(k if i<n else 0):H=step_edges(H,t+j*dt,dt,dx,g,*ed,rhs)
  assert np.all(np.isfinite(H)) and min(H[0].real)>.04
 F=np.array(fo);aud=np.array(audit); ch=np.array(charge)
 ledger=cumulative_simpson(F[:,:,1],x=time,axis=0,initial=0.); relative=ledger[:,:len(j0)]/abs(F[0,:len(j0),0]); ix=np.unravel_index(np.argmax(relative),relative.shape)
 cb=ch[:,0]-ch[0,0]-cumulative_simpson(ch[:,1],x=time,axis=0,initial=0.)
 first=next((row for row in curves if row[3]>0),None)
 cross_t=None
 if first is not None and curves[0][3]<0:
  j=curves.index(first); u,w=curves[j-1:j+1];cross_t=u[0]+(w[0]-u[0])*(-u[3])/(w[3]-u[3])
 first_cross_q=next((w for w in chpaths if w[3]>0),None)
 z.update(charge_path_first=chpaths[0] if chpaths else None,charge_path_last=chpaths[-1] if chpaths else None,charge_path_positive=first_cross_q, beta=b,on=on,phase=a,dx=dx,cfl=cfl,t=T,constraint=aud[:,7:].max(0).tolist(),global_F_min=float(aud[:,0].min()),
  density_min=float(aud[:,1].min()),NEC_min=float(aud[:,2].min()),plus_min=float(aud[:,3].min()),minus_abs_min=float(aud[:,4].min()),
  anti=int(aud[:,5].sum()),trap=int(aud[:,6].sum()),charge=float(np.max(abs(cb))),
  affine_error=float(np.max(abs(F[:,:,0]-F[0,:,0]-ledger))),
  best_recovery=[float(relative[ix]),float(time[ix[0]]),float(labels[ix[1]])],curve_n=len(curves),track_first=curves[0] if curves else None,
  track_last=curves[-1] if curves else None,turn_time=cross_t,turn_bracket=first if cross_t is not None else None)
 return z,curves,chpaths
if __name__=='__main__':
 import itertools
 # Follow-up preregistration: fixed weak contractions .05 and .10 from exact near-zero existence criterion.
 cases=[(.01,b,on,a,.25) for b,on,a in itertools.product([0.,.35,.8],[False,True],[.6,-.6])]
 cases+=[(d,b,on,.6,c) for (d,c),b,on in itertools.product([(.02,.25),(.005,.25),(.005,.125)],[.35,.8],[False,True])]
 cases=[(d,b,False,.6,c) for (d,c),b in itertools.product([(.02,.25),(.01,.25),(.005,.25),(.005,.125)],[.05,.10])]+cases
 cases+=[(.01,-.35,False,-.6,.25),(.01,-.35,True,-.6,.25)]
 results=[]; curves=[]; charges=[]
 for c in cases:
  q,z,h=simulate(*c);i=len(results); results.append(q);curves.extend([[i,*w] for w in z]);charges.extend([[i,*w] for w in h])
  print(c,q['turn_time'],q['global_F_min'],q['anti'],q['best_recovery'],q['constraint'],q['initial_grid_constraints'],q.get('initial_accel_check'),flush=True)
  Path('results.json').write_text(json.dumps(results,indent=2)+'\n')
 with open('charge_tracks.csv','w') as fd:
  w=csv.writer(fd);w.writerow(['case','t','x','R','uR','n']);w.writerows(charges)
 with open('tracks.csv','w') as fd:
  w=csv.writer(fd);w.writerow(['case','t','x','R','uR','rho','pr','f','Uplus','Uminus']);w.writerows(curves)
