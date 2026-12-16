"""Five-doublet characteristic replay, preserving CP258's local diamond update."""
from pathlib import Path
import sys,json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import simpson,cumulative_simpson
from scipy.optimize import brentq
from flat261 import C,stress as flatstress,budget
import diamond as d
import multi as m
# Same chirality signs repeated for every independent species.
d.SIGN=np.array([[[1.],[-1.]]])
OLD=np.array(json.load(open('cp256/mixture_exact.json'))['coefficients'],float)
G=d.G
def setc(CF):
 m.C=CF
 # diamond imported a function referring to m.C; stress is evaluated by species sum.
def prep(alpha,beta,mode,CF=C,L=32,dx=.0125,cut=48):
 setc(CF)
 if mode.startswith('spectral'):
  H=m.build(alpha,beta,L,cut,dx,'project' if mode=='spectral_project' else 'weights')
  R,rig=H['R'],H['diag'];x=H['x']; c=H['c'];f=CubicSpline(x,c,axis=-1);mass=H['m']
 else:
  x=np.linspace(0,9.1,4551);e=alpha*m.exact(x,0).real;c=e[:,:2];cd=e[:,2:]
  if mode=='flat':R=x;mass=np.zeros_like(x)
  else:R,mass=m.geom(x,c,cd,beta)
  f=None; rig=dict(kind=mode)
 ra=CubicSpline(x,R)
 dense=x[(x>=.055)&(x<=7.7)]
 cc=f(dense) if f is not None else alpha*m.exact(dense,0)[:,:2].real
 cd=f(dense,1) if f is not None else alpha*m.exact(dense,0)[:,2:].real
 ro,pr,pt,fl,*_=d.stress(d.c_real(cc),d.c_real(cd),ra(dense),np.zeros_like(dense))
 mass_sp=CubicSpline(x,mass)(dense);Rs=ra(dense)
 P=d.P(Rs,beta)
 H=ra(dense,1)**2-(1-2*G*mass_sp/Rs+P*P)
 dm=CubicSpline(x,mass)(dense,1)-4*np.pi*Rs**2*ro*ra(dense,1)
 # No mass assertion in deliberately flat G=0 control.
 rig=dict(**rig,local_rho_min=float(min(ro)),local_DEC_min=float(min(ro-np.maximum(abs(pr),abs(pt)))),
          local_q_min=float(min(ro+pr)),flux_max=float(max(abs(fl))),
          max_C=float(max(2*G*mass_sp/Rs)),launch_H_residual=float(max(abs(H))),launch_mass_residual=float(max(abs(dm))) if mode!='flat' else None)
 return (ra,f,rig)
def calc(alpha,beta,mode,h,CF=C,L=32,prep_dx=.0125,data=None,T=1.35,right=7.75):
 setc(CF)
 left=.05; Gc=0. if mode=='flat' else G
 if data is None:data=prep(alpha,beta,mode,CF,L,prep_dx)
 ra,f,diag=data;ia=brentq(lambda x:ra(x)-3,2.8,3.2)
 labels=np.array([2.95,3.,3.05,ia])
 obs_t=np.arange(round(T/h)+1)*h
 assert abs(obs_t[-1]-T)<1e-10
 x_audit=np.linspace(1.51,5.84,194); x_ch=np.linspace(1.51,5.84,301)
 assert labels.min()-T>left+T+3*h and labels.max()+T<right-T-3*h
 assert x_audit[0]>left+T+3*h and x_audit[-1]<right-T-3*h
 start,now,tracecheck=d.init(h,alpha,beta,mode,data,left,right)
 X=[];Q=[];Mf=[];Fmass=[];Rho=[];Ch=[];Ac=[];flat=[];sigs=np.array([-1.,1.])
 def sample(k,st,old,follow):
  x,r,s,ch=st; t=k*h
  co=d.transform(ch);co_x=CubicSpline(x,co,axis=-1)(x,1)
  rr=CubicSpline(x,r);ss=CubicSpline(x,s)
  ro,pr,pt,fl,q1,q2=d.stress(co,co_x,r,s)
  gg=np.stack([ro,pr,pt,fl,q1,q2])
  gg_s=CubicSpline(x,gg,axis=-1)
  rows=[]
  for sg,j in ((-1,4),(1,5)):
   xx=labels+sg*t; a=gg_s(xx)
   rows.append(np.stack([rr(xx),ss(xx),rr(xx)*a[j],a[0],a[j]]))
  X.append(rows)
  if k>len(obs_t)-1:return
  iscore=(x>left+t+8*h)&(x<right-t-8*h)
  Rho.append([float(min(ro[iscore])),float(min((ro-np.maximum(abs(pr),abs(pt)))[iscore]))])
  ch0=CubicSpline(x,ch,axis=-1)(x_ch)
  den=np.sum(abs(ch0)**2,axis=(1,2))
  flux=np.sum(d.SIGN*(abs(ch0[:,:,0])**2-abs(ch0[:,:,1])**2),axis=1)
  Ch.append([simpson(den,x=x_ch,axis=-1),flux[:,-1]-flux[:,0]])
  if old is None:Rt=d.P(ra(x_audit),beta)
  else:Rt=(CubicSpline(follow[0],follow[1])(x_audit)-CubicSpline(old[0],old[1])(x_audit))/(2*h)
  R=rr(x_audit);RX=rr(x_audit,1);S=ss(x_audit);a=gg_s(x_audit)
  Fg=np.exp(-2*S)*(RX**2-Rt**2)
  ms=R*(1-Fg)/(2*G)
  mx=4*np.pi*R**2*(a[0]*RX-a[3]*Rt);mt=4*np.pi*R**2*(a[3]*RX-a[1]*Rt)
  Ac.append([float(min(Fg)),float(min(RX)),float(max(1-Fg)),float(max(abs(ms-ms[0]-cumulative_simpson(mx,x=x_audit,initial=0))))])
  Mf.append(ms);Fmass.append(mt)
  if mode=='flat' and (abs(t-.9)<h/4 or abs(t-1.35)<h/4):
   ref=alpha*m.exact(x_audit,t); z=CubicSpline(x,co,axis=-1)(x_audit)
   diff=max(np.max(abs(z[:,0,0]-ref[:,0])),np.max(abs(z[:,0,1]-1j*ref[:,1])))
   flat.append([float(t),float(diff/alpha)])
 sample(0,start,None,now)
 prev=start
 for j in range(1,len(obs_t)+2):
  nxt=d.next_step(prev,now,h,Gc,'implicit')
  assert min(nxt[1])>0 and np.isfinite(nxt[3]).all()
  sample(j,now,prev,nxt)
  prev,now=now,nxt
 X=np.asarray(X)
 all_t=np.arange(len(X))*h
 tx=X[:len(obs_t)]
 U=CubicSpline(all_t,X[:,:,0],axis=0)(obs_t,1)*np.exp(-2*tx[:,:,1])
 U[0]=np.stack([d.P(ra(labels),beta)-ra(labels,1),d.P(ra(labels),beta)+ra(labels,1)])
 DU=U-U[[0]]; I=cumulative_simpson(tx[:,:,2],x=obs_t,axis=0,initial=0.)
 GAIN=-4*np.pi*Gc*I; e=DU-GAIN
 rho=np.array(Rho); ch=np.array(Ch)
 ce=ch[:,0]-ch[0,0]+cumulative_simpson(ch[:,1],x=obs_t,axis=0,initial=0.)
 ms=np.asarray(Mf);me=ms-ms[[0]]-cumulative_simpson(np.asarray(Fmass),x=obs_t,axis=0,initial=0.)
 geo=np.asarray(Ac)
 k1=round(.9/h);k2=round(1.25/h)
 vals=DU[:,0,1]
 # Exclude spectator near-zero starting slopes when testing return after the negative pulse.
 kmax=k1+int(np.argmax(vals[k1:]))
 W=CubicSpline(obs_t,vals)
 roots=[float(brentq(W,a,b))for a,b,va,vb in zip(obs_t[k1:-1],obs_t[k1+1:],vals[k1:-1],vals[k1+1:]) if va*vb<0]
 if Gc==0:roots=[]
 def reg(a):return list(np.asarray(a,dtype=float))
 summary=dict(alpha=alpha,beta=beta,G=Gc,scheme=mode,h=h,n_species=len(CF),T=T,right=right,left=left,launch=diag,trace_check=tracecheck,
   init_labels=labels.tolist(),max_num_rho_early=float(min(rho[:k1+1,0])),min_rho_late=float(min(rho[:,0])),
   least_inward=float(U[:,0,:].max()),smallest_outgoing=float(U[:,1,:].min()),min_F=float(min(geo[:,0])),max_C_t=float(max(geo[:,2])),
   charges_srelative=reg(np.max(abs(ce),axis=0)/ch[0,0]),mass_space=float(max(geo[:,3]))if Gc else None,mass_time=float(np.max(abs(me)))if Gc else None,
   rms_ledger=reg(np.sqrt(np.mean(e[2:]**2,axis=(0,2)))), max_ledger=reg(np.max(abs(e[2:]),axis=(0,2))),flat_field_error=flat,
   incoming_delta_09=reg(DU[k1,0]),outgoing_delta_09=reg(DU[k1,1]),incoming_I_09=reg(I[k1,0]/alpha**2),
   incoming_delta_125=reg(DU[k2,0]),incoming_I_125=reg(I[k2,0]/alpha**2), incoming_delta_final=reg(DU[-1,0]), 
   gain_max_after_09=float(vals[kmax]),gain_max_time=float(obs_t[kmax]),post_gain_zero=roots,
   gain_normalized_09=float(vals[k1]/(Gc*alpha**2))if Gc else None, ledger_09=reg(e[k1,0]), proper_radius_09=reg(tx[k1,0,0]))
 trace=np.column_stack([obs_t,I[:,0,1]/alpha**2,vals,GAIN[:,0,1],U[:,0,1],U[:,1,1],DU[:,1,1],DU[:,0,-1],U[:,0,-1],rho[:,0],geo[:,0]])
 return summary,trace
if __name__=='__main__':
 phase=sys.argv[1]if len(sys.argv)>1 else 'pilot'
 groups={
 'pilot':[(.1,0.,'flat',.0125,32,.02),(.1,0.,'unprojected',.0125,32,.02),(.1,.025,'spectral',.0125,32,.02)],
 'mesh':[(.10,.025,'spectral',h,32,.0125)for h in (.00625,.003125,.0015625)],
 'amplitude':[(a,0.,'unprojected',.003125,32,.0125)for a in (.1,.05,.025)]+[(a,.025,'spectral',.003125,32,.0125)for a in (.05,.025)],
 'controls':[(.1,0.,'flat',.00625,32,.0125),(.1,0.,'flat',.003125,32,.0125),(.1,.025,'spectral',.003125,48,.02),(.1,.025,'spectral_project',.003125,32,.0125),( .024,.025,'old',.003125,32,.0125),(.1,.025,'unprojected',.003125,32,.0125)]}
 out=[];cache={}
 for a,b,k,h,L,dx in groups[phase]:
  CF=OLD if k=='old' else C; mode='spectral'if k=='old'else k
  u=(a,b,k,L,dx)
  if u not in cache:cache[u]=prep(a,b,mode,CF,L,dx)
  v,t=calc(a,b,mode,h,CF,L,dx,cache[u]);v['profile']=k
  out.append(v);Path(phase+'.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
  np.savetxt(f'{phase}_{len(out)}.csv',t,fmt='%.14e',delimiter=',',header='t,I_in_per_alpha2,dU_in,ledger_in,U_in,U_out,dU_out,dU_equalR_in,U_equalR_in,min_rho,Fmin')
  print(k,h,a,b,v['incoming_delta_09'][1],v['gain_normalized_09'],v['incoming_delta_final'][1],v['least_inward'],v['post_gain_zero'],v['max_ledger'],v['launch']['max_C'],v['launch']['local_DEC_min'],v['max_num_rho_early'],flush=True)
