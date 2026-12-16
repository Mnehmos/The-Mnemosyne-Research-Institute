"""CP266: reconstruct pinned sourced geometries and audit both slopes on one ray."""
import os,sys,json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
HOME=Path(__file__).resolve().parent
qa=sys.argv[1] if len(sys.argv)>1 else 'weak'
def assess(t,A,G,tag):
 # Columns from solver: (R,S,D,V,rho,p_r,p_t,fl,Q,N), last two optional.
 R,S,D,V,rho,pr,pt,fl=A[:,:,:8].transpose(2,0,1)
 K=R*V;E=np.exp(2*S)
 Tln=rho-pr
 Tnn=(rho+pr-2*fl)/E
 mu=.5*(R-D*K)  # geometric G m_Misner–Sharp
 ca=lambda x:cumulative_simpson(x,x=t,axis=0,initial=0)
 lam=ca(E)
 mass_null=-2*np.pi*G*R**2*(D*Tln+V*Tnn)
 m0=ca((-2*np.pi*G*R**2*D*Tln)*E)
 m1=ca((-2*np.pi*G*R**2*V*Tnn)*E)
 ssource=4*np.pi*G*R*Tnn
 B=4*np.pi*G*R**2*Tln
 lin=(D-D[0])-ca(ssource*E)
 cross=(K-K[0])-(ca(B*E)-lam)
 mass=(mu-mu[0])-ca(mass_null*E)
 rad=(R-R[0])+ca(D*E)
 trace=abs(rho-pr-2*pt).max()
 assert trace<2e-13
 assert abs((mu-mu[0])-m0-m1).max()<max(5e-5,abs(mass).max()+1e-10)
 ith=len(D[0])//2
 if tag=='weak':ith=1
 def roots(z):
  ii=np.flatnonzero((z[:-1]>0)&(z[1:]<=0))
  g=CubicSpline(t,z)
  return None if not len(ii) else float(brentq(g,t[ii[0]],t[ii[0]+1]))
 def at(x,k=ith):
  v=[R,D,V,K,mu,rho,B,lam,m0,m1,ssource]
  return dict(zip(('R','D','V','K','mu','rho','B','lambda','mass_mixed','mass_null','D_prime'),
                  [float(CubicSpline(t,z[:,k])(x)) for z in v]))
 dose=ca(np.maximum(0,-ssource)*E)
 slope_deficit=D[0]
 assert min(slope_deficit)>0 and np.all(K[0]>0)
 assert np.min(V[0])>0
 stops=[roots(K[:,k]) for k in range(K.shape[1])]
 # On nominal numerical K>0 prefix, plus endpoint at interpolated first loss.
 doses=np.array([CubicSpline(t,dose[:,k])(t[-1] if s is None else s) for k,s in enumerate(stops)])
 sigs=np.array([min(D[:np.searchsorted(t,t[-1] if s is None else s)+1,k]) for k,s in enumerate(stops)])
 b=B.max(axis=0)
 cap=np.maximum(0,-ssource).max(axis=0)
 deadline=K[0]/(1-b)
 gate=deadline*cap/slope_deficit
 summary=dict(trace_err=float(trace),error_max={j:float(abs(z).max()) for j,z in [('D',lin),('K',cross),('mu',mass),('R',rad)]},
  center_t_first_outgoing_loss=stops[ith],n_losses=sum(x is not None for x in stops),N_rays=int(K.shape[1]),
  label_central_start=at(0),label_central_end=at(t[-1]),min_sampled_ordinary_rho=float(rho.min()),max_b=float(b.max()),min_b=float(B.min()),
  max_two_way=int(np.count_nonzero((D<0)&(V>0))),min_inward_deficit_in_open_prefix=float(sigs.min()),
  max_dose_fraction=float(max(doses/slope_deficit)),central_dose_fraction=float(doses[ith]/slope_deficit[ith]),
  max_conditional_gate=float(gate.max()),central_conditional_gate=float(gate[ith]),central_cap=float(cap[ith]),central_deadline=float(deadline[ith]))
 if stops[ith] is not None:summary['central_first_outgoing_loss']=at(stops[ith])
 if tag=='weak':
  summary['central_t09']=at(.9)
  summary['delta_in_09']=float(D[0,ith]-CubicSpline(t,D[:,ith])(.9))
  summary['dotmu_t09']=float(CubicSpline(t,mass_null[:,ith])(.9))
  summary['mass_budgets_inward_improvement']=float(max(D[0,ith]-D[:,ith]))
 if A.shape[-1]>8:
  # Bound B using |Q| <= N, with sign checked from independent contractions.
  Q,N=A[:,:,8:].transpose(2,0,1)
  num=8*np.pi*G*N/(R*np.exp(S))
  qsrc=8*np.pi*G*Q/(R*np.exp(S))
  summary['angular_bound_max']=float(num.max())
  summary['angular_trace_closure']=float(abs(qsrc-B).max())
  assert summary['angular_trace_closure']<1e-8
  assert np.all(B<=num+1e-8)
  summary['norm_cap_gate_max']=float(max(K[0]*cap/((1-num.max(0))*D[0])))
  summary['norm_cap_gate_central']=float((K[0]*cap/((1-num.max(0))*D[0]))[ith])
 # Save every 4th sample for compact independent postchecks, all metrics used full mesh.
 aux=np.c_[t,R[:,ith],S[:,ith],D[:,ith],V[:,ith],rho[:,ith],pr[:,ith],pt[:,ith],fl[:,ith],mu[:,ith],lam[:,ith],B[:,ith],mass_null[:,ith],dose[:,ith],m0[:,ith],m1[:,ith]]
 return summary,aux

def weak():
 p=HOME/'original261';os.chdir(p);sys.path.insert(0,str(p))
 import evolve261 as q
 d=q.d;G=q.G
 A=.1; b=.025
 def calc(h,mode,prep):
  left=.05;right=7.75;T=1.35
  ra,_,_=prep
  ell=np.array([2.95,3.,3.05,brentq(lambda x:ra(x)-3,2.8,3.2)])
  start,cur,_=d.init(h,A,b,mode,prep,left,right)
  rows=[];prev=None
  def sample(x,r,s,ch,t):
   xp=ell-t;assert np.all((xp>x[0]+2*h)&(xp<x[-1]-2*h))
   rr=CubicSpline(x,r);ss=CubicSpline(x,s)
   cc=d.transform(ch);sc=CubicSpline(x,cc,axis=-1)
   # Independent stress evaluation at actual sample radius, without interpolating nodal stress.
   den=d.stress(sc(xp),sc(xp,1),rr(xp),ss(xp))
   rows.append(np.column_stack([rr(xp),ss(xp),rr(xp,1),den.T]))
  sample(*start,0)
  prev=start
  t=np.arange(round(T/h)+3)*h
  for i in range(1,len(t)):
   sample(*cur,t[i]);nxt=d.next_step(prev,cur,h,G,'implicit');prev,cur=cur,nxt
  C=np.array(rows); dR=CubicSpline(t,C[:,:,0],axis=0)(t[:-2],1); E=np.exp(2*C[:-2,:,1])
  dR[0]=d.P(ra(ell),b)-ra(ell,1)
  v=dR+2*C[:-2,:,2]
  state=np.concatenate((C[:-2,:,:2],(-dR/E)[:,:,None],v[:,:,None],C[:-2,:,3:7]),axis=2)
  return assess(t[:-2],state,G,'weak')
 results=[]
 for mode in ('unprojected','spectral'):
  prep=q.prep(A,b,mode)
  for h in (.00625,.003125,.0015625):
   out,a=calc(h,mode,prep);out.update(h=h,mode=mode)
   out['upstream_gain_match']=float(abs(out['delta_in_09']-(.00014547653283081274 if mode=='unprojected' else .0001382426236))) if h==.0015625 else None
   results.append(out);publish('weak',results,a if h==.0015625 else None)
def compact():
 p=HOME/'original241';os.chdir(p);sys.path.insert(0,str(p))
 import reconstruct as q
 from prior233 import rhs,step
 from cp236 import derv
 G=q.G
 parts,k,L,aux,_=q.make()
 up=json.load(open('result.json'))
 def one(c,geo,ce,dx,Tend):
  x=np.arange(-round(1.60/dx),round(1.60/dx)+1)*dx
  s=ce+x;R0,_=geo.sol(s)
  a,b,*_=derv(k,L,c,s)
  state=np.zeros((8,len(x)),complex);state[0]=R0;state[4:]=[a,b,a.conj(),b.conj()]
  t=np.linspace(0,Tend,round(Tend/(dx/4))+1);dt=t[1]
  I=np.linspace(-.24,.24,193)
  Z=[]
  for j,ti in enumerate(t):
   _,v=rhs(state,dx,0.,True)
   R,S,P,U,Rx,Sx,Px,Rxx,rho,pr,pt,f,norm,rad=v
   H=state[4:].reshape(2,2,-1)
   Q=2*np.imag(H[0,0].conj()*H[0,1]-H[1,0].conj()*H[1,1])
   V=P+Rx; D=(Rx-P)*np.exp(-2*S)
   z=CubicSpline(x,np.c_[R,S,D,V,rho,pr,pt,f,Q,norm.sum(0)],axis=0)(I-ti)
   assert I.min()-ti>x[0]+ti+8*dx and I.max()-ti<x[-1]-ti-8*dx
   Z.append(z)
   if j+1<len(t):state=step(state,dt,dx,0)
   assert state[0].real.min()>.25 and np.isfinite(state).all()
  return assess(t,np.array(Z),G,'compact')
 results=[]
 best=min((x for x in parts if x[3]),key=lambda x:x[3][0]['F'])
 assert abs(best[3][0]['F']-up['extrema']['F'])<1e-9 and abs(best[3][0]['s']-up['extrema']['s'])<1e-7
 for phase,c,g,ext,info in parts:
  if not ext:continue
  for dx in ((.005,.0025,.00125) if phase==best[0] else (.0025,)):
   out,a=one(c,g,ext[0]['s'],dx,.2)
   out.update(phase=phase,dx=dx,start_compactness=1-ext[0]['F'],launch_radius=ext[0]['s'],positive_projector=info.get('converged'))
   results.append(out);publish('compact',results,a)
def publish(typ,res,a):
 x=res[-1]
 print(typ,{k:x[k] for k in ('N_rays','n_losses','center_t_first_outgoing_loss','max_two_way','min_sampled_ordinary_rho','max_b','max_dose_fraction','max_conditional_gate','error_max')},flush=True)
 (HOME/(typ+'.json')).write_text(json.dumps(res,sort_keys=True,indent=2)+'\n')
 if a is not None:np.savetxt(HOME/(typ+'_trace_'+str(len(res))+'.csv'),a[::4],fmt='%.13e',delimiter=',',header='t,R,S,D,V,rho,pr,pt,fl,mu,lambda,B,muprime,positive_dose,mixed_mass_int,null_mass_int')
if qa=='weak':weak()
elif qa=='compact':compact()
else:raise ValueError(qa)
